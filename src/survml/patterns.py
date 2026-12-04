r"""Pattern-mining primitives: frequent itemsets, frequent sequences and sequential rules.

Small, dependency-free implementations used by the integrated methods of
:mod:`survml.itemsets` and :mod:`survml.sequences`:

* :func:`frequent_itemsets` — level-wise Apriori (Agrawal and Srikant, 1994) on
  a Boolean transaction matrix;
* :func:`frequent_sequences` — PrefixSpan-style depth-first growth of frequent
  sequences of single events (Pei et al., 2004) with the *earliest* embedding of
  every pattern in every trace, which also gives the occurrence times of its
  events;
* :func:`sequential_rules` — rules :math:`X\Rightarrow Y` between unordered sets
  of events, every event of :math:`X` before every event of :math:`Y`
  (the rule type of RuleGrowth, Fournier-Viger et al., 2015), enumerated with
  anti-monotone support pruning.

Support is the *fraction* of transactions (traces) that contain the pattern.
"""

from __future__ import annotations

from itertools import combinations
from typing import Dict, Iterable, List, Sequence, Tuple

import numpy as np
import pandas as pd

__all__ = ["frequent_itemsets", "frequent_sequences", "sequential_rules", "Trace", "build_traces"]


# ----------------------------------------------------------------------------- itemsets
def frequent_itemsets(transactions: Sequence[Iterable], min_support: float = 0.05, max_len: int | None = None,
                      items: Sequence | None = None) -> pd.DataFrame:
    """Apriori on a list of transactions (iterables of hashable items).

    Returns a DataFrame with columns ``itemset`` (frozenset), ``support``
    (fraction) and ``count``, ordered by length and support. The empty itemset
    is not reported.
    """
    trans = [frozenset(t) for t in transactions]
    n = len(trans)
    if n == 0:
        return pd.DataFrame(columns=["itemset", "support", "count"])
    vocab = sorted({i for t in trans for i in t}, key=str) if items is None else list(items)
    col = {it: k for k, it in enumerate(vocab)}
    B = np.zeros((n, len(vocab)), dtype=bool)
    for r, t in enumerate(trans):
        for it in t:
            if it in col:
                B[r, col[it]] = True
    minc = min_support * n
    counts = B.sum(0)
    level = {(k,): B[:, k] for k in range(len(vocab)) if counts[k] >= minc - 1e-9}
    rows = [(frozenset([vocab[k[0]]]), int(v.sum())) for k, v in level.items()]
    L = 1
    while level and (max_len is None or L < max_len):
        keys = sorted(level)
        nxt = {}
        prev = set(keys)
        for a in range(len(keys)):
            for b in range(a + 1, len(keys)):
                ka, kb = keys[a], keys[b]
                if ka[:-1] != kb[:-1]:
                    break
                cand = ka + (kb[-1],)
                if any(cand[:i] + cand[i + 1:] not in prev for i in range(len(cand))):
                    continue
                cover = level[ka] & B[:, kb[-1]]
                c = int(cover.sum())
                if c >= minc - 1e-9:
                    nxt[cand] = cover
                    rows.append((frozenset(vocab[i] for i in cand), c))
        level = nxt
        L += 1
    out = pd.DataFrame(rows, columns=["itemset", "count"])
    out["support"] = out["count"] / n
    out["length"] = out["itemset"].map(len)
    return out.sort_values(["length", "support"], ascending=[True, False]).reset_index(drop=True)[
        ["itemset", "support", "count", "length"]]


# ----------------------------------------------------------------------------- traces
class Trace:
    """One case: its events in time order and the end of its observation."""

    __slots__ = ("case", "events", "times", "end", "first")

    def __init__(self, case, events, times, end=None):
        times = np.asarray(times, dtype=float)
        o = np.argsort(times, kind="mergesort")
        self.case = case
        self.events = [events[k] for k in o]
        self.times = times[o]
        if end is None:
            end = float(self.times[-1]) if self.times.size else 0.0
        self.end = float(end)
        first = {}
        for ev, tm in zip(self.events, self.times):
            first.setdefault(ev, tm)
        self.first = first

    def __len__(self):
        return len(self.events)

    def __repr__(self):  # pragma: no cover - cosmetic
        return f"Trace({self.case!r}, {list(zip(self.events, self.times))}, end={self.end})"


def build_traces(log: pd.DataFrame, case: str = "case", event: str = "event", time: str = "time",
                 end: pd.Series | None = None, first_occurrence: bool = False) -> List[Trace]:
    """Convert an event log (one row per event) into :class:`Trace` objects.

    ``end`` maps cases to the end of their observation (censoring time); by
    default it is the time of the last event. Cases that appear in ``end`` but
    have no event get an empty trace: they count in the supports (they contain
    no pattern) but never enter a risk set. ``first_occurrence`` keeps only the
    first occurrence of every event in a trace.
    """
    df = log[[case, event, time]].copy()
    if np.issubdtype(df[time].dtype, np.datetime64):
        raise TypeError("convert timestamps to numbers (e.g. days since the first visit) first")
    df = df.sort_values([case, time], kind="mergesort")
    if first_occurrence:
        df = df.drop_duplicates([case, event], keep="first")
    out = []
    for c, g in df.groupby(case, sort=False):
        e_end = None if end is None else end.get(c, None)
        out.append(Trace(c, list(g[event]), g[time].to_numpy(dtype=float), e_end))
    if end is not None:
        seen = set(df[case].unique())
        out += [Trace(c, [], np.array([]), float(v)) for c, v in end.items() if c not in seen]
    return out


# ----------------------------------------------------------------------------- sequences
def _next_positions(trace: Trace, start: int, item) -> int:
    ev = trace.events
    for k in range(start, len(ev)):
        if ev[k] == item:
            return k
    return -1


def frequent_sequences(traces: Sequence[Trace], min_support: float = 0.05, max_len: int = 4,
                       strict: bool = True) -> pd.DataFrame:
    """Frequent sequences of single events (PrefixSpan with earliest embeddings).

    Parameters
    ----------
    traces : list of Trace
    min_support : float
        Minimum fraction of traces that contain the sequence in order.
    max_len : int
        Longest sequence reported.
    strict : bool
        If ``True`` consecutive events of a pattern must have strictly
        increasing times (events with equal times are simultaneous and do not
        follow each other).

    Returns
    -------
    DataFrame
        ``sequence`` (tuple), ``support``, ``count``, ``length``, ``positions``
        (dict ``trace index → tuple of event positions`` of the earliest
        embedding).
    """
    n = len(traces)
    minc = min_support * n
    rows = []

    def grow(prefix, proj):
        # proj: dict trace_idx -> positions tuple of the earliest embedding of prefix
        if len(prefix) >= max_len:
            return
        cand: Dict[object, Dict[int, Tuple[int, ...]]] = {}
        for ti, pos in proj.items():
            tr = traces[ti]
            last = pos[-1] if pos else -1
            last_t = tr.times[last] if pos else -np.inf
            seen = set()
            for k in range(last + 1, len(tr.events)):
                ev = tr.events[k]
                if ev in seen:
                    continue
                if strict and pos and not tr.times[k] > last_t:
                    continue
                seen.add(ev)
                cand.setdefault(ev, {})[ti] = pos + (k,)
        for ev in sorted(cand, key=str):
            sub = cand[ev]
            if len(sub) >= minc - 1e-9:
                seq = prefix + (ev,)
                rows.append((seq, len(sub) / n, len(sub), len(seq), sub))
                grow(seq, sub)

    grow((), {i: () for i in range(n)})
    out = pd.DataFrame(rows, columns=["sequence", "support", "count", "length", "positions"])
    return out.sort_values(["length", "support"], ascending=[True, False]).reset_index(drop=True)


# ----------------------------------------------------------------------------- sequential rules
def _rule_support(traces, X, Y):
    """Traces that support X ⇒ Y and the times (t_X, t_Y) per trace.

    ``t_X`` is the time at which the last antecedent event has occurred (first
    occurrences); ``t_Y`` the time at which every consequent event has occurred
    strictly after ``t_X`` (first occurrence after ``t_X``).
    """
    sup = {}
    for ti, tr in enumerate(traces):
        f = tr.first
        if not all(x in f for x in X):
            continue
        tx = max(f[x] for x in X)
        ty = -np.inf
        ok = True
        for y in Y:
            idx = np.nonzero((np.asarray(tr.events, dtype=object) == y) & (tr.times > tx))[0]
            if idx.size == 0:
                ok = False
                break
            ty = max(ty, tr.times[idx[0]])
        if ok:
            sup[ti] = (tx, ty)
    return sup


def sequential_rules(traces: Sequence[Trace], min_support: float = 0.01, min_confidence: float = 0.1,
                     max_antecedent: int = 3, max_consequent: int = 2) -> pd.DataFrame:
    r"""Sequential rules :math:`X\Rightarrow Y` between unordered event sets.

    A trace supports the rule if every event of :math:`X` occurs (first
    occurrence) before every event of :math:`Y` occurs. Support is the fraction
    of supporting traces, confidence :math:`\mathrm{supp}(X\Rightarrow Y)/\mathrm{supp}(X)`.
    Support is anti-monotone in both sides, so both sides are grown level-wise
    with pruning.

    Returns
    -------
    DataFrame
        ``antecedent``, ``consequent`` (frozensets), ``support``, ``confidence``,
        ``count``, ``antecedent_count``, ``supporters`` (dict trace index →
        ``(t_X, t_Y)``).
    """
    n = len(traces)
    minc = min_support * n
    item_count: Dict[object, int] = {}
    for tr in traces:
        for ev in tr.first:
            item_count[ev] = item_count.get(ev, 0) + 1
    items = sorted([i for i, c in item_count.items() if c >= minc - 1e-9], key=str)
    # antecedent sets that are frequent themselves
    ante_sets = frequent_itemsets([set(tr.first) for tr in traces], min_support, max_antecedent, items)
    ante_count = {s: c for s, c in zip(ante_sets["itemset"], ante_sets["count"])}
    rows = []
    for X in ante_count:
        Xs = tuple(sorted(X, key=str))
        # level 1 consequents
        level = {}
        for y in items:
            if y in X:
                continue
            sup = _rule_support(traces, Xs, (y,))
            if len(sup) >= minc - 1e-9:
                level[(y,)] = sup
        L = 1
        while level:
            for Ys, sup in level.items():
                conf = len(sup) / ante_count[X]
                if conf >= min_confidence:
                    rows.append((X, frozenset(Ys), len(sup) / n, conf, len(sup), ante_count[X], sup))
            if L >= max_consequent:
                break
            keys = sorted(level, key=lambda k: tuple(map(str, k)))
            nxt = {}
            for a in range(len(keys)):
                for b in range(a + 1, len(keys)):
                    if keys[a][:-1] != keys[b][:-1]:
                        continue
                    cand = keys[a] + (keys[b][-1],)
                    if any(tuple(sorted(c, key=str)) not in level for c in combinations(cand, L)):
                        continue
                    sup = _rule_support(traces, Xs, cand)
                    if len(sup) >= minc - 1e-9:
                        nxt[cand] = sup
            level = nxt
            L += 1
    out = pd.DataFrame(rows, columns=["antecedent", "consequent", "support", "confidence", "count",
                                      "antecedent_count", "supporters"])
    return out.sort_values(["confidence", "support"], ascending=False).reset_index(drop=True)
