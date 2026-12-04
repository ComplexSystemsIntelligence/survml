r"""Integrated survival analysis and frequent itemset-based association rules (competing risks).

The method of Csalódi and Abonyi (2021, Mathematics 9: 463; Csalódi, 2024,
ch. 4) follows subjects over discrete periods :math:`k=1,\dots,K`. In every
period a subject at risk shows a set of *triggering events* (e.g. the courses
a student failed) and possibly a *consequent event*: one of the competing
outcomes :math:`e_1,\dots,e_C` (dropout, graduation). Frequent itemset mining
in each period finds the relevant combinations of triggering events, and the
association rules :math:`X^*_p(k)\Rightarrow e_c(k)` carry their support and
confidence

.. math:: \mathrm{conf}\bigl(X^*_p(k)\Rightarrow e_c(k)\bigr)=\frac{\mathrm{supp}\,X_p(k)}{\mathrm{supp}\,X^*_p(k)} .

The supports of the consequent events alone give the cumulative incidence
functions directly, either from the cause-specific hazards (eq. 4.10)

.. math:: \mathrm{CIF}^c_{CS}(t_k)=\sum_{f\le k}\mathrm{supp}\,e_c(f)\prod_{f'<f}\Bigl(1-\sum_q\mathrm{supp}\,e_q(f')\Bigr),

which is the discrete-time Aalen–Johansen estimator, or from the
subdistribution hazards (eq. 4.11), which keep the subjects of competing
events in the risk set. Segmenting the subjects by a *sequence of frequent
itemsets* :math:`\langle X_{p_1}(1)\to\dots\to X_{p_k}(k)\rangle` and repeating the
estimate in the segment (eq. 4.12) gives the incidence of an outcome for
subjects with a given history of triggering events — the predictive use of
the method (:meth:`PeriodItemsetSurvival.predict_cif`).
"""

from __future__ import annotations

from typing import Dict, Iterable, Mapping

import numpy as np
import pandas as pd

from .patterns import frequent_itemsets

__all__ = ["PeriodItemsetSurvival", "discrete_cif"]


def discrete_cif(at_risk: np.ndarray, events: np.ndarray, cause: int, method: str = "cs") -> np.ndarray:
    r"""Cumulative incidence of ``cause`` from per-period risk sets and event counts.

    Parameters
    ----------
    at_risk : ndarray, shape (K,)
        :math:`N_k`, subjects at risk at the start of period :math:`k`.
    events : ndarray, shape (C, K)
        :math:`d_{q}(k)`, subjects with consequent event :math:`q` in period :math:`k`
        (row ``q-1`` for cause ``q``).
    cause : int
        Cause of interest (1-based).
    method : {"cs", "sd", "sdw"}
        Cause-specific (Aalen–Johansen, eq. 4.10) or subdistribution (eq. 4.11)
        form; ``"sdw"`` (new) is the subdistribution form in which the subjects of
        competing events stay in the risk set with the inverse-probability-of-censoring
        weight :math:`\hat G(t_{f-1})/\hat G(t_{f'-1})` of Fine and Gray. With
        censoring, ``"sd"`` keeps them with full weight and underestimates the
        incidence; ``"sdw"`` coincides with the cause-specific form.
    """
    N = np.asarray(at_risk, dtype=float)
    D = np.atleast_2d(np.asarray(events, dtype=float))
    c = cause - 1
    with np.errstate(divide="ignore", invalid="ignore"):
        if method == "cs":
            h_all = np.where(N > 0, D.sum(0) / N, 0.0)
            S = np.cumprod(1 - h_all)
            S_prev = np.concatenate([[1.0], S[:-1]])
            hc = np.where(N > 0, D[c] / N, 0.0)
            return np.cumsum(hc * S_prev)
        if method in ("sd", "sdw"):
            other = np.delete(D, c, axis=0).sum(0)
            if method == "sd":
                Nstar = N + np.concatenate([[0.0], np.cumsum(other)[:-1]])
            else:
                # censored in period f: at risk at f, no event, not at risk at f+1
                N_next = np.concatenate([N[1:], [N[-1] - D[:, -1].sum()]])
                cens = np.clip(N - D.sum(0) - N_next, 0, None)
                cens[-1] = 0.0  # those left after the last period end the follow-up
                surv_c = np.where(N - D.sum(0) > 0, 1 - cens / np.maximum(N - D.sum(0), 1e-300), 1.0)
                G = np.cumprod(surv_c)  # P(uncensored after period f)
                G_before = np.concatenate([[1.0], G[:-1]])  # P(uncensored at the start of period f)
                K = N.size
                Nstar = N.copy()
                for f in range(K):
                    for fp in range(f):
                        if other[fp] > 0 and G_before[fp] > 0:
                            Nstar[f] += other[fp] * G_before[f] / G_before[fp]
            hc = np.where(Nstar > 0, D[c] / Nstar, 0.0)
            return 1 - np.cumprod(1 - hc)
    raise ValueError("method must be 'cs', 'sd' or 'sdw'")


class PeriodItemsetSurvival:
    r"""Frequent itemsets of triggering events per period, rules to competing outcomes and CIFs.

    Parameters
    ----------
    min_support : float
        Minimum support of the frequent itemsets in every period (fraction of
        the subjects at risk in that period).
    max_len : int
        Longest itemset (including the consequent event).
    cumulative : bool
        If ``True`` a subject's triggering events accumulate over the periods
        (e.g. a failed course stays "uncompleted" until it is passed or
        explicitly removed); otherwise each period has its own events.
    method : {"cs", "sd", "sdw"}
        Default form of the cumulative incidence functions (see :func:`discrete_cif`).
    min_segment : int
        Smallest segment for which :meth:`predict_cif` reports a curve.

    Attributes
    ----------
    periods_ : ndarray
        The periods :math:`1..K`.
    at_risk_ : ndarray
        :math:`N_k`.
    events_ : DataFrame
        Consequent events per cause and period.
    itemsets_ : dict
        ``{period: DataFrame of frequent itemsets}``.
    rules_ : DataFrame
        All rules :math:`X^*(k)\Rightarrow e_c(k)` with support, confidence, lift and counts.
    """

    def __init__(self, min_support: float = 0.02, max_len: int = 4, cumulative: bool = False,
                 method: str = "cs", min_segment: int = 10):
        self.min_support = min_support
        self.max_len = max_len
        self.cumulative = cumulative
        self.method = method
        self.min_segment = min_segment

    @staticmethod
    def outcome_item(cause) -> str:
        return f"=>{cause}"

    def fit(self, events: pd.DataFrame, outcomes: pd.DataFrame, subject: str = "subject", period: str = "period",
            item: str = "item", time: str = "time", cause: str = "cause", cause_names: Mapping | None = None):
        """Mine the periods.

        Parameters
        ----------
        events : DataFrame
            Triggering events, one row per (subject, period, item).
        outcomes : DataFrame
            One row per subject: last period at risk (``time``) and ``cause``
            (0 = censored at the end of that period, 1..C = consequent event in
            that period).
        cause_names : mapping, optional
            Labels of the causes (e.g. ``{1: "dropout", 2: "graduation"}``).
        """
        out = outcomes[[subject, time, cause]].drop_duplicates(subject).set_index(subject)
        self.subjects_ = out.index.to_numpy()
        self.time_ = out[time].astype(int)
        self.cause_ = out[cause].astype(int)
        self.causes_ = sorted(int(c) for c in pd.unique(self.cause_) if c > 0)
        self.cause_names_ = {c: (cause_names or {}).get(c, str(c)) for c in self.causes_}
        K = int(self.time_.max())
        self.periods_ = np.arange(1, K + 1)
        ev = events[[subject, period, item]].copy()
        ev = ev[ev[subject].isin(self.subjects_)]
        ev[period] = ev[period].astype(int)
        by = {(s, k): set(g[item]) for (s, k), g in ev.groupby([subject, period])}
        self._items = {}
        for s in self.subjects_:
            acc: set = set()
            for k in range(1, int(self.time_[s]) + 1):
                cur = by.get((s, k), set())
                acc = (acc | cur) if self.cumulative else set(cur)
                self._items[(s, k)] = frozenset(acc)
        self.at_risk_ = np.array([(self.time_ >= k).sum() for k in self.periods_], dtype=float)
        evc = np.zeros((len(self.causes_), K))
        for i, c in enumerate(self.causes_):
            tc = self.time_[self.cause_ == c]
            evc[i] = np.bincount(tc, minlength=K + 1)[1:]
        self.events_ = pd.DataFrame(evc.T, index=pd.Index(self.periods_, name="period"),
                                    columns=[self.cause_names_[c] for c in self.causes_])
        self._event_counts = evc
        self.itemsets_, rules = {}, []
        for k in self.periods_:
            risk = [s for s in self.subjects_ if self.time_[s] >= k]
            trans = []
            for s in risk:
                tr = set(self._items[(s, k)])
                if self.time_[s] == k and self.cause_[s] > 0:
                    tr.add(self.outcome_item(self.cause_[s]))
                trans.append(tr)
            fi = frequent_itemsets(trans, self.min_support, self.max_len)
            self.itemsets_[int(k)] = fi
            sup = dict(zip(fi["itemset"], fi["support"]))
            cnt = dict(zip(fi["itemset"], fi["count"]))
            Nk = len(risk)
            for c in self.causes_:
                oi = self.outcome_item(c)
                s_c = sup.get(frozenset([oi]), 0.0)
                for iset, s in sup.items():
                    if oi not in iset:
                        continue
                    ante = iset - {oi}
                    if ante and ante not in sup:
                        continue
                    s_a = sup[ante] if ante else 1.0
                    conf = s / s_a
                    rules.append({"period": int(k), "antecedent": ante, "consequent": self.cause_names_[c],
                                  "cause": c, "support": s, "confidence": conf,
                                  "lift": conf / s_c if s_c > 0 else np.nan, "count": cnt[iset],
                                  "antecedent_count": Nk if not ante else cnt[ante], "at_risk": Nk,
                                  "length": len(ante)})
        self.rules_ = pd.DataFrame(rules)
        if len(self.rules_):
            self.rules_ = self.rules_.sort_values(["period", "cause", "confidence"],
                                                  ascending=[True, True, False]).reset_index(drop=True)
        return self

    # -------------------------------------------------------------- estimates
    def baseline_cif(self, cause: int, method: str | None = None) -> pd.Series:
        """Cumulative incidence of ``cause`` for the whole population (eqs. 4.10/4.11)."""
        i = self.causes_.index(cause)
        D = np.zeros((len(self.causes_), len(self.periods_)))
        D[:] = self._event_counts
        D = np.vstack([D[i], np.delete(D, i, axis=0)]) if len(self.causes_) > 1 else D
        v = discrete_cif(self.at_risk_, D, 1, method or self.method)
        return pd.Series(v, index=pd.Index(self.periods_, name="period"), name=self.cause_names_[cause])

    def segment(self, pattern: Mapping[int, Iterable]) -> np.ndarray:
        """Subjects that support every itemset of ``pattern`` (``{period: itemset}``)."""
        keep = []
        for s in self.subjects_:
            ok = True
            for k, X in pattern.items():
                X = frozenset(X)
                if self.time_[s] < k or not X <= self._items.get((s, int(k)), frozenset()):
                    ok = False
                    break
            if ok:
                keep.append(s)
        return np.array(keep)

    def pattern_cif(self, pattern: Mapping[int, Iterable], cause: int, method: str | None = None,
                    return_counts: bool = False):
        r"""CIF of ``cause`` in the segment supporting a sequence of itemsets (eq. 4.12).

        The curve starts at the first period of the pattern; before it the
        segment is event-free by construction.
        """
        seg = self.segment(pattern)
        K = len(self.periods_)
        if seg.size == 0:
            s = pd.Series(np.full(K, np.nan), index=pd.Index(self.periods_, name="period"))
            return (s, seg) if return_counts else s
        tt = self.time_.loc[seg].to_numpy()
        cc = self.cause_.loc[seg].to_numpy()
        N = np.array([(tt >= k).sum() for k in self.periods_], dtype=float)
        D = np.vstack([np.bincount(tt[cc == q], minlength=K + 1)[1:] for q in self.causes_]).astype(float)
        i = self.causes_.index(cause)
        D = np.vstack([D[i], np.delete(D, i, axis=0)]) if len(self.causes_) > 1 else D
        v = discrete_cif(N, D, 1, method or self.method)
        s = pd.Series(v, index=pd.Index(self.periods_, name="period"), name=self.cause_names_[cause])
        if return_counts:
            return s, pd.DataFrame({"at_risk": N, **{self.cause_names_[q]: D[j] for j, q in enumerate(
                [cause] + [q for q in self.causes_ if q != cause])}}, index=s.index)
        return s

    def match(self, history: Mapping[int, Iterable]) -> Dict[int, frozenset]:
        """The longest frequent itemset of every period contained in a subject's history."""
        pat = {}
        for k, items in history.items():
            items = frozenset(items)
            fi = self.itemsets_.get(int(k))
            if fi is None or not len(fi):
                continue
            cands = [s for s in fi["itemset"] if s <= items and not any(str(x).startswith("=>") for x in s)]
            if cands:
                best = max(cands, key=lambda s: (len(s), float(fi.loc[fi["itemset"] == s, "support"].iloc[0])))
                pat[int(k)] = best
        return pat

    def predict_cif(self, history: Mapping[int, Iterable], cause: int, method: str | None = None):
        """Predicted CIF of ``cause`` for a subject with triggering events ``{period: items}``.

        The history is matched to frequent itemsets (:meth:`match`); if the
        segment is smaller than ``min_segment``, the constraints of the earliest
        periods are dropped one by one. Returns ``(cif, pattern, segment_size)``.
        """
        pat = self.match(history)
        keys = sorted(pat)
        while True:
            p = {k: pat[k] for k in keys}
            seg = self.segment(p)
            if seg.size >= self.min_segment or not keys:
                break
            keys = keys[1:]
        return self.pattern_cif(p, cause, method), p, int(seg.size)

    def top_rules(self, cause: int, n: int = 10, min_length: int = 1) -> pd.DataFrame:
        """Rules to ``cause`` with the largest confidence (antecedents of at least ``min_length`` items)."""
        r = self.rules_
        r = r[(r["cause"] == cause) & (r["length"] >= min_length)]
        return r.sort_values(["confidence", "support"], ascending=False).head(n).reset_index(drop=True)
