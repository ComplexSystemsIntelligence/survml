r"""Integrated survival analysis and sequential pattern mining: time-dependent confidences.

Frequent sequences and sequential rules say *what* tends to follow a history of
events; survival analysis says *when*. Csalódi, Bagyura, Vathy-Fogarassy and
Abonyi (2024, Knowledge-Based Systems 296: 111885) and Csalódi, Bagyura and
Abonyi (2024, MethodsX 12: 102535) turn the confidence of a continuation into a
function of the elapsed time,

.. math:: \mathrm{conf}(\alpha^l\to\alpha_{l+1},t)=\bigl[1-S(\alpha^l\to\alpha_{l+1},t)\bigr]\,\mathrm{conf}(\alpha^l\to\alpha_{l+1}),

where :math:`S` is the Kaplan–Meier curve of the times elapsed between the last
event of the antecedent :math:`\alpha^l` and the consequent event in the
supporting traces (eqs. 5.6–5.10). For later continuations the confidences are
chained (eq. 5.13), and for sequential rules :math:`X\Rightarrow Y` between
unordered sets the elapsed time runs from the last antecedent to the last
consequent event (eqs. 5.16–5.20). Bootstrap resampling of the traces gives
pointwise confidence bands, and log-rank tests compare the timing of different
continuations or of subgroups.

Addition of survml (new): **censoring-aware confidence functions**
(``estimator="censored"``). A trace that shows the antecedent but ends (or is
stopped by a terminal event such as death) before the consequent has been
observed does not count against the rule in the original estimate. Here every
antecedent trace enters the risk set at the time of its last antecedent event;
the consequent is the event of interest, the end of observation censors and
the listed terminal events compete, so that

.. math:: \mathrm{conf}(\alpha^l\to\alpha_{l+1},t)=\widehat{\mathrm{CIF}}(t)

(Aalen–Johansen). With complete follow-up and no terminal events this equals
the original estimate exactly; its limit is the confidence of the rule.
"""

from __future__ import annotations

from typing import Iterable, List, Sequence

import numpy as np
import pandas as pd

from ._utils import as_rng
from .core import AalenJohansen, KaplanMeier, logrank_test
from .patterns import Trace, build_traces, frequent_sequences, sequential_rules

__all__ = ["FrequentSequenceSurvival", "SequentialRuleSurvival", "embed"]


def embed(trace: Trace, seq: Sequence, strict: bool = True) -> tuple | None:
    """Positions of the earliest embedding of ``seq`` in ``trace`` (``None`` if absent)."""
    pos, last, last_t = [], -1, -np.inf
    ev, tm = trace.events, trace.times
    for item in seq:
        k = last + 1
        while k < len(ev) and not (ev[k] == item and (not strict or not pos or tm[k] > last_t)):
            k += 1
        if k >= len(ev):
            return None
        pos.append(k)
        last, last_t = k, tm[k]
    return tuple(pos)


def _confidence_curve(durations, events, grid, conf=None):
    """Original estimate ``conf·(1−KM)`` or censoring-aware CIF on ``grid``."""
    durations = np.asarray(durations, dtype=float)
    if durations.size == 0:
        return np.zeros(len(grid))
    if conf is not None:  # thesis estimator: KM of the supporters' elapsed times
        km = KaplanMeier().fit(durations, np.ones(durations.size))
        return conf * km.cdf(grid)
    aj = AalenJohansen().fit(durations, events)
    return aj.predict(grid, 1)


class _TimedRules:
    """Shared machinery: populations, curves, bootstrap and tests."""

    estimator: str
    terminal: Iterable
    traces_: List[Trace]

    def _population(self, idx, rule):  # pragma: no cover - abstract
        raise NotImplementedError

    def _curve(self, rule, grid, idx=None):
        idx = np.arange(len(self.traces_)) if idx is None else np.asarray(idx)
        dur, ev, n_ante, n_sup, sup_dt = self._population(idx, rule)
        if self.estimator == "support":
            conf = n_sup / n_ante if n_ante else 0.0
            return _confidence_curve(sup_dt, None, grid, conf)
        return _confidence_curve(dur, ev, grid)

    def confidence_function(self, rule, grid=None, n_boot: int = 0, alpha: float = 0.05,
                            sample_size: int | None = None, random_state=None) -> pd.DataFrame:
        r"""Time-dependent confidence of a rule on a time grid, with optional bootstrap band.

        ``rule`` is a row index of :attr:`rules_` (or the rule itself, see the
        subclasses). The bootstrap redraws ``sample_size`` traces with
        replacement ``n_boot`` times and takes the :math:`\alpha/2` and
        :math:`1-\alpha/2` percentiles at every grid point.
        """
        rule = self._resolve(rule)
        if grid is None:
            _, _, _, _, dt = self._population(np.arange(len(self.traces_)), rule)
            hi = np.max(dt) if len(dt) else 1.0
            grid = np.linspace(0, hi, 200)
        grid = np.asarray(grid, dtype=float)
        out = pd.DataFrame({"time": grid, "confidence": self._curve(rule, grid)})
        if n_boot:
            rng = as_rng(random_state)
            n = len(self.traces_)
            m = n if sample_size is None else int(sample_size)
            draws = np.vstack([self._curve(rule, grid, rng.integers(0, n, m)) for _ in range(n_boot)])
            out["lower"] = np.percentile(draws, 100 * alpha / 2, axis=0)
            out["upper"] = np.percentile(draws, 100 * (1 - alpha / 2), axis=0)
        return out

    def elapsed_times(self, rule) -> np.ndarray:
        """Elapsed times of the supporting traces (antecedent end → consequent)."""
        return self._population(np.arange(len(self.traces_)), self._resolve(rule))[4]

    def survival_data(self, rule) -> pd.DataFrame:
        """Durations and event codes of the antecedent traces (1 = consequent, 2 = terminal, 0 = censored)."""
        idx = np.arange(len(self.traces_))
        dur, ev, *_ = self._population(idx, self._resolve(rule))
        return pd.DataFrame({"case": [self.traces_[i].case for i in self._last_idx], "duration": dur, "event": ev})

    def compare(self, rules: Sequence, **kwargs):
        """Log-rank test of the elapsed times of several rules (e.g. continuations of one antecedent)."""
        t, g = [], []
        for r in rules:
            dt = self.elapsed_times(r)
            t.append(dt)
            g += [str(self._label(self._resolve(r)))] * len(dt)
        t = np.concatenate(t)
        return logrank_test(t, np.ones(t.size), np.array(g), **kwargs)

    def compare_groups(self, rule, attribute: pd.Series, **kwargs):
        """Log-rank test of the rule's (censoring-aware) durations across groups of a case attribute."""
        sd = self.survival_data(rule)
        grp = sd["case"].map(attribute)
        ok = grp.notna().to_numpy()
        return logrank_test(sd["duration"].to_numpy()[ok], (sd["event"].to_numpy() == 1)[ok],
                            grp.to_numpy()[ok], **kwargs)


class FrequentSequenceSurvival(_TimedRules):
    r"""Frequent sequence mining with time-dependent confidences of event continuations.

    Parameters
    ----------
    min_support : float
        Minimum support of the frequent sequences.
    max_len : int
        Longest sequence.
    strict : bool
        Events of a sequence must follow each other in strictly increasing time.
    estimator : {"support", "censored"}
        ``"support"`` — the published estimate :math:`\mathrm{conf}\cdot(1-S)` from the
        supporting traces; ``"censored"`` — the censoring-aware Aalen–Johansen
        estimate (new, see the module notes).
    terminal : iterable, optional
        Events that end a trace and compete with every continuation (e.g. death).

    Attributes
    ----------
    traces_ : list of Trace
    sequences_ : DataFrame
        Frequent sequences with support and earliest embeddings.
    rules_ : DataFrame
        Continuations :math:`\alpha^l\to\alpha_{l+1}`: ``antecedent``, ``consequent``,
        ``support``, ``confidence``, ``cumulative_confidence`` (eq. 5.4 relative to
        the first event), ``count``, ``antecedent_count``, ``median_elapsed``.
    """

    def __init__(self, min_support: float = 0.05, max_len: int = 4, strict: bool = True,
                 estimator: str = "censored", terminal: Iterable = ()):
        self.min_support = min_support
        self.max_len = max_len
        self.strict = strict
        self.estimator = estimator
        self.terminal = tuple(terminal)

    def fit(self, log: pd.DataFrame = None, case: str = "case", event: str = "event", time: str = "time",
            end: pd.Series | None = None, traces: List[Trace] | None = None):
        """Mine an event log (one row per event) or a list of traces."""
        self.traces_ = traces if traces is not None else build_traces(log, case, event, time, end)
        self.sequences_ = frequent_sequences(self.traces_, self.min_support, self.max_len, self.strict)
        cnt = {s: c for s, c in zip(self.sequences_["sequence"], self.sequences_["count"])}
        rows = []
        n = len(self.traces_)
        for seq, c, pos in zip(self.sequences_["sequence"], self.sequences_["count"], self.sequences_["positions"]):
            if len(seq) < 2:
                continue
            ante = seq[:-1]
            dts = [self.traces_[i].times[p[-1]] - self.traces_[i].times[p[-2]] for i, p in pos.items()]
            rows.append({"sequence": seq, "antecedent": ante, "consequent": seq[-1], "support": c / n,
                         "confidence": c / cnt[ante], "cumulative_confidence": c / cnt[seq[:1]], "count": c,
                         "antecedent_count": cnt[ante], "median_elapsed": float(np.median(dts))})
        self.rules_ = pd.DataFrame(rows)
        if len(self.rules_):
            self.rules_ = self.rules_.sort_values(["confidence", "support"], ascending=False).reset_index(drop=True)
        return self

    # ---------------------------------------------------------------- helpers
    def _resolve(self, rule):
        """``rule``: row index, a full sequence (tuple) or ``(sequence, split)``.

        ``split`` is the length of the antecedent :math:`l`; the continuation of
        interest is the last event (the "⇒" of eq. 5.11 before the last event).
        """
        if isinstance(rule, (int, np.integer)):
            seq = tuple(self.rules_.loc[int(rule), "sequence"])
            return seq, len(seq) - 1
        if isinstance(rule, tuple) and len(rule) == 2 and isinstance(rule[1], (int, np.integer)) \
                and isinstance(rule[0], (tuple, list)):
            return tuple(rule[0]), int(rule[1])
        seq = tuple(rule)
        return seq, len(seq) - 1

    @staticmethod
    def _label(rule):
        seq, l = rule
        return " → ".join(map(str, seq[:l])) + " ⇒ " + " → ".join(map(str, seq[l:]))

    def _population(self, idx, rule):
        seq, l = rule
        dur, ev, dts, last = [], [], [], []
        n_ante = n_sup = 0
        for i in idx:
            tr = self.traces_[i]
            pa = embed(tr, seq[:l], self.strict)
            if pa is None:
                continue
            n_ante += 1
            t0 = tr.times[pa[-1]]
            pf = embed(tr, seq, self.strict)
            last.append(i)
            if pf is not None and pf[:l] == pa:
                d = tr.times[pf[-1]] - t0
                dts.append(d)
                n_sup += 1
                dur.append(d)
                ev.append(1)
                continue
            if pf is not None:  # supported through a later antecedent embedding
                n_sup += 1
                dts.append(tr.times[pf[-1]] - tr.times[pf[l - 1]])
            stop = tr.end - t0
            code = 0
            for k in range(pa[-1] + 1, len(tr.events)):
                if tr.events[k] in self.terminal:
                    stop, code = tr.times[k] - t0, 2
                    break
            dur.append(max(stop, 0.0))
            ev.append(code)
        self._last_idx = last
        return np.array(dur), np.array(ev, dtype=int), n_ante, n_sup, np.array(dts)

    def continuations(self, antecedent: Sequence, horizons: Sequence[float] = ()) -> pd.DataFrame:
        """All frequent continuations of an antecedent sequence, with confidences at given horizons."""
        ante = tuple(antecedent)
        r = self.rules_[self.rules_["antecedent"].map(tuple) == ante].copy()
        for h in horizons:
            r[f"conf@{h:g}"] = [float(self._curve((tuple(s), len(ante)), [h])[0]) for s in r["sequence"]]
        return r.reset_index(drop=True)

    def predict(self, history: Sequence, horizon: float, top: int = 10) -> pd.DataFrame:
        """Next events after a history (ordered events), ranked by confidence within ``horizon``.

        Every frequent antecedent that is a subsequence of the history and ends
        with its last event is used; for each predicted event the longest
        antecedent wins.
        """
        hist = tuple(history)
        tr = Trace("_", list(hist), np.arange(len(hist), dtype=float))
        best = {}
        for _, r in self.rules_.iterrows():
            ante = tuple(r["antecedent"])
            if ante[-1] != hist[-1] or embed(tr, ante, False) is None or r["consequent"] in hist:
                continue
            k = r["consequent"]
            if k not in best or len(ante) > len(best[k]["antecedent"]) or (
                    len(ante) == len(best[k]["antecedent"]) and r["confidence"] > best[k]["confidence"]):
                best[k] = r
        rows = []
        for k, r in best.items():
            c = float(self._curve((tuple(r["sequence"]), len(r["antecedent"])), [horizon])[0])
            rows.append({"antecedent": tuple(r["antecedent"]), "predicted": k, "support": r["support"],
                         "confidence": r["confidence"], f"confidence@{horizon:g}": c})
        out = pd.DataFrame(rows)
        if len(out):
            out = out.sort_values(f"confidence@{horizon:g}", ascending=False).head(top).reset_index(drop=True)
        return out


class SequentialRuleSurvival(_TimedRules):
    r"""Sequential rules :math:`X\Rightarrow Y` with time-dependent support and confidence.

    Parameters
    ----------
    min_support, min_confidence : float
    max_antecedent, max_consequent : int
        Largest event sets on the two sides.
    estimator : {"support", "censored"}
        As in :class:`FrequentSequenceSurvival`.
    terminal : iterable, optional
        Terminal (competing) events.

    Attributes
    ----------
    rules_ : DataFrame
        ``antecedent``, ``consequent``, ``support``, ``confidence``, counts and
        ``median_elapsed``.
    """

    def __init__(self, min_support: float = 0.01, min_confidence: float = 0.1, max_antecedent: int = 3,
                 max_consequent: int = 2, estimator: str = "censored", terminal: Iterable = ()):
        self.min_support = min_support
        self.min_confidence = min_confidence
        self.max_antecedent = max_antecedent
        self.max_consequent = max_consequent
        self.estimator = estimator
        self.terminal = tuple(terminal)

    def fit(self, log: pd.DataFrame = None, case: str = "case", event: str = "event", time: str = "time",
            end: pd.Series | None = None, traces: List[Trace] | None = None):
        self.traces_ = traces if traces is not None else build_traces(log, case, event, time, end)
        r = sequential_rules(self.traces_, self.min_support, self.min_confidence, self.max_antecedent,
                             self.max_consequent)
        r["median_elapsed"] = [float(np.median([ty - tx for tx, ty in s.values()])) for s in r["supporters"]]
        self.rules_ = r
        return self

    def _resolve(self, rule):
        if isinstance(rule, (int, np.integer)):
            r = self.rules_.loc[int(rule)]
            return frozenset(r["antecedent"]), frozenset(r["consequent"])
        X, Y = rule
        return frozenset(X), frozenset(Y)

    @staticmethod
    def _label(rule):
        X, Y = rule
        return "{" + ", ".join(sorted(map(str, X))) + "} ⇒ {" + ", ".join(sorted(map(str, Y))) + "}"

    def _population(self, idx, rule):
        X, Y = rule
        dur, ev, dts, last = [], [], [], []
        n_ante = n_sup = 0
        for i in idx:
            tr = self.traces_[i]
            f = tr.first
            if not all(x in f for x in X):
                continue
            n_ante += 1
            last.append(i)
            tx = max(f[x] for x in X)
            arr = np.asarray(tr.events, dtype=object)
            ty, ok = -np.inf, True
            for y in Y:
                k = np.nonzero((arr == y) & (tr.times > tx))[0]
                if k.size == 0:
                    ok = False
                    break
                ty = max(ty, tr.times[k[0]])
            if ok:
                n_sup += 1
                dts.append(ty - tx)
                dur.append(ty - tx)
                ev.append(1)
                continue
            stop, code = tr.end - tx, 0
            term = np.nonzero(np.isin(arr, list(self.terminal)) & (tr.times > tx))[0] if self.terminal else []
            if len(term):
                stop, code = tr.times[term[0]] - tx, 2
            dur.append(max(stop, 0.0))
            ev.append(code)
        self._last_idx = last
        return np.array(dur), np.array(ev, dtype=int), n_ante, n_sup, np.array(dts)

    def predict(self, events: Iterable, horizon: float, top: int = 10) -> pd.DataFrame:
        """Predicted consequents for a set of present events (cf. Table 5.6 of the thesis).

        Rules whose antecedent is contained in ``events`` and whose consequent
        contains none of them are used; for the same consequent the largest
        antecedent takes precedence.
        """
        E = frozenset(events)
        best = {}
        for i, r in self.rules_.iterrows():
            X, Y = frozenset(r["antecedent"]), frozenset(r["consequent"])
            if not X <= E or Y & E:
                continue
            if Y not in best or len(X) > len(best[Y][1]["antecedent"]) or (
                    len(X) == len(best[Y][1]["antecedent"]) and r["confidence"] > best[Y][1]["confidence"]):
                best[Y] = (i, r)
        rows = []
        for Y, (i, r) in best.items():
            c = float(self._curve((frozenset(r["antecedent"]), Y), [horizon])[0])
            rows.append({"source": ", ".join(sorted(map(str, r["antecedent"]))),
                         "predicted": ", ".join(sorted(map(str, Y))), "support": r["support"],
                         "confidence": r["confidence"], f"confidence@{horizon:g}": c})
        out = pd.DataFrame(rows)
        if len(out):
            out = out.sort_values("confidence", ascending=False).head(top).reset_index(drop=True)
        return out
