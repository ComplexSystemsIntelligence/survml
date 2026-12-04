r"""Root causes of long durations by Cox regression (setup and changeover times).

Ruppert, Csalódi and Abonyi (2021, Computers & Industrial Engineering 153:
107026) treat the duration of a machine setup as a survival time: the event is
the end of the changeover, and a longer "survival" is a loss. A Cox model
with categorical factors (product, operator, shift, machine) gives the factors
that significantly prolong the changeovers — the root causes that the
single-minute exchange of die (SMED) philosophy wants to remove. The same
analysis fits any duration of a process step: service, repair, waiting,
processing, length of stay.

:class:`DurationRootCause` wraps the Cox model of :mod:`lifelines` and adds

* one-hot coding of the factors with a chosen reference level,
* likelihood-ratio tests of whole factors and Holm-adjusted Wald tests of the levels,
* the proportional-hazards check (Schoenfeld residuals, Grambsch and Therneau,
  1994) with automatic stratification of the factors that violate it,
* expected (median) durations of every level and the excess time over the
  best level — the potential gain of removing a root cause.

A hazard ratio below one means a *slower* completion, i.e. a longer duration.
"""

from __future__ import annotations

from typing import Sequence

import numpy as np
import pandas as pd
from scipy import stats

from ._utils import holm

__all__ = ["DurationRootCause"]


class DurationRootCause:
    """Cox-regression analysis of the factors behind long durations.

    Parameters
    ----------
    factors : sequence of str
        Categorical columns (products, operators, ...).
    numeric : sequence of str, optional
        Numeric columns.
    reference : dict, optional
        Reference level per factor (default: the most frequent level).
    alpha : float
        Significance level of the proportional-hazards check.
    stratify_violations : bool
        Refit with factors that violate the PH assumption as strata.
    penalizer : float
        Ridge penalty of the Cox fit (helps with rare levels).
    min_count : int
        Levels with fewer observations are merged into ``"other"``.
    """

    def __init__(self, factors: Sequence[str], numeric: Sequence[str] = (), reference: dict | None = None,
                 alpha: float = 0.05, stratify_violations: bool = True, penalizer: float = 0.0, min_count: int = 5):
        self.factors = list(factors)
        self.numeric = list(numeric)
        self.reference = reference or {}
        self.alpha = alpha
        self.stratify_violations = stratify_violations
        self.penalizer = penalizer
        self.min_count = min_count

    def _design(self, df, factors):
        parts = [df[self.numeric].astype(float)] if self.numeric else []
        for f in factors:
            x = df[f].astype(str).where(df[f].astype(str).isin(self.levels_[f]), "other")
            ref = self.reference_[f]
            levels = [lv for lv in self.levels_[f] if lv != ref]
            parts.append(pd.DataFrame({f"{f}[{lv}]": (x == lv).astype(float) for lv in levels}, index=df.index))
        return pd.concat(parts, axis=1) if parts else pd.DataFrame(index=df.index)

    def fit(self, df: pd.DataFrame, duration: str, event: str | None = None):
        from lifelines import CoxPHFitter

        d = df.copy()
        if event is None:
            event = "_event"
            d[event] = 1
        self.levels_, self.reference_ = {}, {}
        for f in self.factors:
            vc = d[f].astype(str).value_counts()
            keep = list(vc[vc >= self.min_count].index)
            if (vc < self.min_count).any():
                keep.append("other")
            self.levels_[f] = keep
            self.reference_[f] = str(self.reference.get(f, vc.index[0]))
        X = self._design(d, self.factors)
        data = pd.concat([X, d[[duration, event]]], axis=1)
        cph = CoxPHFitter(penalizer=self.penalizer).fit(data, duration, event)
        self.strata_ = []
        self.ph_test_ = None
        if self.stratify_violations and len(X.columns):
            try:
                from lifelines.statistics import proportional_hazard_test

                ph = proportional_hazard_test(cph, data, time_transform="rank").summary
                self.ph_test_ = ph
                bad = ph.index[ph["p"] < self.alpha]
                viol = sorted({c.split("[")[0] for c in bad if c.split("[")[0] in self.factors})
                if viol:
                    self.strata_ = viol
                    rest = [f for f in self.factors if f not in viol]
                    X = self._design(d, rest)
                    data = pd.concat([X, d[viol].astype(str), d[[duration, event]]], axis=1)
                    cph = CoxPHFitter(penalizer=self.penalizer).fit(data, duration, event, strata=viol)
            except Exception:  # noqa: BLE001 - the check is advisory
                pass
        self.model_ = cph
        s = cph.summary.copy()
        s["p_holm"] = holm(s["p"].to_numpy())
        s["interpretation"] = np.where(s["exp(coef)"] < 1, "longer duration", "shorter duration")
        self.summary_ = s
        # likelihood-ratio test of every factor (drop the factor and refit)
        rows = []
        tested = [f for f in self.factors if f not in self.strata_]
        for f in tested:
            others = [g for g in tested if g != f]
            X0 = self._design(d, others)
            cols = [d[self.strata_].astype(str)] if self.strata_ else []
            data0 = pd.concat([X0] + cols + [d[[duration, event]]], axis=1)
            if X0.shape[1] == 0 and not self.strata_:
                ll0 = _null_loglik(d[duration].to_numpy(), d[event].to_numpy())
            else:
                ll0 = CoxPHFitter(penalizer=self.penalizer).fit(data0, duration, event,
                                                               strata=self.strata_ or None).log_likelihood_
            lr = 2 * (cph.log_likelihood_ - ll0)
            k = len(self.levels_[f]) - 1
            rows.append({"factor": f, "LR": lr, "df": k, "p": float(stats.chi2.sf(lr, k))})
        self.factor_tests_ = pd.DataFrame(rows).set_index("factor") if rows else pd.DataFrame()
        self._data = d
        self._duration, self._event = duration, event
        return self

    def level_durations(self, factor: str, quantile: float = 0.5) -> pd.DataFrame:
        """Model-based median (or other quantile) duration of every level of ``factor``.

        The other covariates are held at the sample means (numeric) and at the
        reference levels (factors); ``excess`` is the difference from the
        fastest level.
        """
        rows = []
        base = {c: 0.0 for c in self.model_.params_.index}
        for n in self.numeric:
            base[n] = float(self._data[n].mean())
        for lv in self.levels_[factor]:
            x = dict(base)
            col = f"{factor}[{lv}]"
            if col in x:
                x[col] = 1.0
            X = pd.DataFrame([x])
            if self.strata_:
                for s in self.strata_:
                    X[s] = self._data[s].astype(str).mode().iloc[0]
            sf = self.model_.predict_survival_function(X)
            tt = sf.index.to_numpy()
            v = sf.iloc[:, 0].to_numpy()
            hit = np.nonzero(v <= 1 - quantile)[0]
            rows.append({"level": lv, "n": int((self._data[factor].astype(str) == lv).sum()),
                         "duration": float(tt[hit[0]]) if hit.size else np.inf})
        out = pd.DataFrame(rows).set_index("level")
        out["excess"] = out["duration"] - out["duration"].min()
        return out.sort_values("duration", ascending=False)


def _null_loglik(t, e):
    """Cox partial log-likelihood with no covariates (Efron ties, as in lifelines)."""
    order = np.argsort(t)
    t, e = t[order], e[order]
    ll = 0.0
    for u in np.unique(t[e > 0]):
        d = np.sum((t == u) & (e > 0))
        r = np.sum(t >= u)
        ll -= float(np.sum(np.log(r - np.arange(d))))
    return ll
