r"""Classical non-parametric building blocks of the integrated methods.

Every integrated algorithm of :mod:`survml` ends in one of three empirical
estimators, and this module implements them once, with case weights, so that
cluster memberships, bootstrap multiplicities and inverse-probability weights can
enter directly:

* :class:`KaplanMeier` — the product-limit estimator of the survival function
  :math:`S(t)=\prod_{t_f\le t}(1-m_f/N_f)` (Kaplan and Meier, 1958), with
  Greenwood variance, log–log confidence intervals, quantiles, restricted
  means and optional left truncation (delayed entry);
* :class:`NelsonAalen` — the cumulative hazard :math:`\Lambda(t)=\sum_{t_f\le t} m_f/N_f`;
* :class:`AalenJohansen` — cumulative incidence functions of competing risks,
  :math:`\mathrm{CIF}_c(t)=\sum_{t_f\le t} S(t_{f-1})\,m_{c,f}/N_f`
  (Aalen and Johansen, 1978);
* :func:`logrank_test` — the k-sample log-rank test with Fleming–Harrington
  weights, and :func:`pairwise_logrank` with Holm's correction;
* :func:`bootstrap_band` — percentile bands of any curve-valued statistic.

The results are checked against :mod:`lifelines` and :mod:`sksurv` in the test
suite. Event codes follow one convention throughout the package: ``0`` is
censoring, ``1, 2, ...`` are the causes of failure.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, Sequence

import numpy as np
import pandas as pd
from scipy import stats

from ._utils import as_rng, check_surv, holm, step_eval

__all__ = [
    "KaplanMeier",
    "NelsonAalen",
    "AalenJohansen",
    "LogRankResult",
    "logrank_test",
    "pairwise_logrank",
    "survival_table",
    "bootstrap_band",
]


def survival_table(time, event=None, weights=None, entry=None) -> pd.DataFrame:
    """Risk-set table at the distinct observed times.

    Columns: ``time``, ``at_risk`` (:math:`N_f`), ``events`` (:math:`m_f`, all
    causes), ``censored`` and one column ``events_<c>`` per cause. With weights
    the counts are sums of weights. ``entry`` gives delayed-entry times (left
    truncation): a subject is at risk on ``(entry, time]``.
    """
    t, e, w = check_surv(time, event, weights)
    if entry is None:
        en = np.zeros_like(t)
    else:
        en = np.asarray(entry, dtype=float).ravel()
        if en.size != t.size or np.any(en > t):
            raise ValueError("entry must be as long as time and not exceed it")
    ut = np.unique(t)
    causes = np.unique(e[e > 0])
    order = np.argsort(t, kind="mergesort")
    ts, ws = t[order], w[order]
    # weight leaving at or after u (still at risk at u): suffix sums
    left_cum = np.concatenate([[0.0], np.cumsum(ws)])
    idx_left = np.searchsorted(ts, ut, side="left")
    leaving_before = left_cum[idx_left]
    total = ws.sum()
    if entry is None:
        at_risk = total - leaving_before
    else:
        o2 = np.argsort(en, kind="mergesort")
        cum_en = np.concatenate([[0.0], np.cumsum(w[o2])])
        entered = cum_en[np.searchsorted(en[o2], ut, side="left")]  # entry < u
        at_risk = entered - leaving_before
    pos = np.searchsorted(ut, t)
    ev = np.bincount(pos, weights=w * (e > 0), minlength=ut.size)
    ce = np.bincount(pos, weights=w * (e == 0), minlength=ut.size)
    out = pd.DataFrame({"time": ut, "at_risk": at_risk, "events": ev, "censored": ce})
    for c in causes:
        out[f"events_{c}"] = np.bincount(pos, weights=w * (e == c), minlength=ut.size)
    return out


class _StepCurve:
    """Mixin: evaluation of a fitted right-continuous step function."""

    timeline_: np.ndarray
    _left: float = 1.0

    def _eval(self, values, t):
        return step_eval(self.timeline_, values, np.atleast_1d(np.asarray(t, dtype=float)), left=self._left)


class KaplanMeier(_StepCurve):
    r"""Kaplan–Meier product-limit estimator with weights and delayed entry.

    Parameters
    ----------
    conf_level : float
        Level of the pointwise confidence intervals (log–log transformation
        of the Greenwood variance).

    Attributes
    ----------
    timeline_ : ndarray
        Distinct observed times :math:`t_f`.
    survival_ : ndarray
        :math:`\hat S(t_f)`.
    at_risk_, events_ : ndarray
        :math:`N_f` and :math:`m_f` (sums of weights).
    variance_ : ndarray
        Greenwood variance of :math:`\hat S(t_f)`.
    ci_lower_, ci_upper_ : ndarray
        Pointwise confidence limits.
    """

    def __init__(self, conf_level: float = 0.95):
        self.conf_level = conf_level

    def fit(self, time, event=None, weights=None, entry=None):
        """Fit to times, event indicators (any positive code is an event), weights."""
        tab = survival_table(time, event, weights, entry)
        n, d = tab["at_risk"].to_numpy(), tab["events"].to_numpy()
        with np.errstate(divide="ignore", invalid="ignore"):
            h = np.where(n > 0, d / n, 0.0)
        s = np.cumprod(1.0 - h)
        with np.errstate(divide="ignore", invalid="ignore"):
            g = np.where(n - d > 0, d / (n * (n - d)), 0.0)
        gw = np.cumsum(g)
        self.table_ = tab
        self.timeline_ = tab["time"].to_numpy()
        self.at_risk_, self.events_ = n, d
        self.survival_ = s
        self.variance_ = s**2 * gw
        z = stats.norm.ppf(0.5 + self.conf_level / 2)
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            ll = np.log(-np.log(s))
            se = np.sqrt(gw) / np.abs(np.log(s))
            lo = np.exp(-np.exp(ll + z * se))
            hi = np.exp(-np.exp(ll - z * se))
        ok = (s > 0) & (s < 1)
        self.ci_lower_ = np.where(ok, lo, s)
        self.ci_upper_ = np.where(ok, hi, s)
        self.n_ = float(np.sum(check_surv(time, event, weights)[2]))
        return self

    def predict(self, t) -> np.ndarray:
        """:math:`\\hat S(t)` at the times ``t``."""
        return self._eval(self.survival_, t)

    survival_function = predict

    def cdf(self, t) -> np.ndarray:
        """:math:`1-\\hat S(t)`."""
        return 1.0 - self.predict(t)

    def quantile(self, p: float = 0.5) -> float:
        """Smallest time with :math:`\\hat S(t)\\le 1-p` (``inf`` if never reached)."""
        hit = np.nonzero(self.survival_ <= 1.0 - p + 1e-12)[0]
        return float(self.timeline_[hit[0]]) if hit.size else float("inf")

    @property
    def median_(self) -> float:
        return self.quantile(0.5)

    def rmst(self, tau: float) -> float:
        r"""Restricted mean survival time :math:`\int_0^\tau \hat S(u)\,du`."""
        x = np.concatenate([[0.0], self.timeline_[self.timeline_ < tau], [tau]])
        y = np.concatenate([[1.0], self.survival_[self.timeline_ < tau]])
        return float(np.sum(np.diff(x) * y))

    def to_frame(self) -> pd.DataFrame:
        return pd.DataFrame({"time": self.timeline_, "survival": self.survival_, "lower": self.ci_lower_,
                             "upper": self.ci_upper_, "at_risk": self.at_risk_, "events": self.events_})


class NelsonAalen(_StepCurve):
    r"""Nelson–Aalen estimator of the cumulative hazard :math:`\hat\Lambda(t)=\sum_{t_f\le t} m_f/N_f`."""

    _left = 0.0

    def fit(self, time, event=None, weights=None, entry=None):
        tab = survival_table(time, event, weights, entry)
        n, d = tab["at_risk"].to_numpy(), tab["events"].to_numpy()
        with np.errstate(divide="ignore", invalid="ignore"):
            h = np.where(n > 0, d / n, 0.0)
            v = np.where(n > 0, d / n**2, 0.0)
        self.timeline_ = tab["time"].to_numpy()
        self.hazard_ = h
        self.cumulative_hazard_ = np.cumsum(h)
        self.variance_ = np.cumsum(v)
        return self

    def predict(self, t) -> np.ndarray:
        return self._eval(self.cumulative_hazard_, t)


class AalenJohansen(_StepCurve):
    r"""Aalen–Johansen estimator of the cumulative incidence functions.

    For cause :math:`c`,

    .. math:: \widehat{\mathrm{CIF}}_c(t)=\sum_{t_f\le t}\hat S(t_{f-1})\,\frac{m_{c,f}}{N_f},

    where :math:`\hat S` is the all-cause Kaplan–Meier curve. The cause-specific
    curves sum to :math:`1-\hat S(t)`.

    Attributes
    ----------
    causes_ : ndarray
        The cause codes found in the data.
    cif_ : dict
        ``{cause: ndarray}`` of :math:`\widehat{\mathrm{CIF}}_c(t_f)`.
    survival_ : ndarray
        All-cause survival.
    """

    _left = 0.0

    def fit(self, time, event, weights=None, entry=None):
        tab = survival_table(time, event, weights, entry)
        n, d = tab["at_risk"].to_numpy(), tab["events"].to_numpy()
        with np.errstate(divide="ignore", invalid="ignore"):
            h = np.where(n > 0, d / n, 0.0)
        s = np.cumprod(1.0 - h)
        s_prev = np.concatenate([[1.0], s[:-1]])
        self.timeline_ = tab["time"].to_numpy()
        self.survival_ = s
        self.causes_ = np.array(sorted(int(c.split("_")[1]) for c in tab.columns if c.startswith("events_")))
        self.cif_ = {}
        for c in self.causes_:
            dc = tab[f"events_{c}"].to_numpy()
            with np.errstate(divide="ignore", invalid="ignore"):
                hc = np.where(n > 0, dc / n, 0.0)
            self.cif_[int(c)] = np.cumsum(s_prev * hc)
        self.table_ = tab
        return self

    def predict(self, t, cause: int = 1) -> np.ndarray:
        if int(cause) not in self.cif_:
            return np.zeros(np.atleast_1d(t).shape)
        return self._eval(self.cif_[int(cause)], t)

    def to_frame(self) -> pd.DataFrame:
        out = pd.DataFrame({"time": self.timeline_, "survival": self.survival_})
        for c, v in self.cif_.items():
            out[f"cif_{c}"] = v
        return out


@dataclass
class LogRankResult:
    """Result of :func:`logrank_test`."""

    statistic: float
    df: int
    p_value: float
    groups: list
    observed: np.ndarray
    expected: np.ndarray
    weighting: str = "logrank"
    extra: dict = field(default_factory=dict)

    def __repr__(self) -> str:  # pragma: no cover - cosmetic
        return (f"LogRankResult(chi2={self.statistic:.3f}, df={self.df}, p={self.p_value:.4g}, "
                f"groups={self.groups})")


def logrank_test(time, event, group, weights=None, weighting: str = "logrank", p: float = 0.0,
                 q: float = 0.0) -> LogRankResult:
    r"""k-sample log-rank test with optional Fleming–Harrington :math:`G^{\rho,\gamma}` weights.

    Parameters
    ----------
    time, event : array-like
        Right-censored sample (any positive code is an event).
    group : array-like
        Group labels.
    weights : array-like, optional
        Case weights.
    weighting : {"logrank", "fh", "wilcoxon"}
        ``"fh"`` uses :math:`\hat S(t-)^p(1-\hat S(t-))^q` of the pooled sample;
        ``"wilcoxon"`` (Gehan–Breslow) weights by the size of the risk set.

    Returns
    -------
    LogRankResult
        :math:`\chi^2` statistic with :math:`k-1` degrees of freedom.
    """
    t, e, w = check_surv(time, event, weights)
    g = np.asarray(group)
    labels = list(pd.unique(g))
    k = len(labels)
    if k < 2:
        raise ValueError("at least two groups are needed")
    d_all = (e > 0).astype(float) * w
    ut = np.unique(t[e > 0])
    pos_all = np.searchsorted(ut, t)
    # pooled risk set and events at the event times
    order = np.argsort(t)
    ts, ws = t[order], w[order]
    suffix = np.concatenate([np.cumsum(ws[::-1])[::-1], [0.0]])
    N = suffix[np.searchsorted(ts, ut, side="left")]
    D = np.bincount(pos_all[e > 0], weights=d_all[e > 0], minlength=ut.size)
    Nk = np.zeros((k, ut.size))
    Dk = np.zeros((k, ut.size))
    for j, lab in enumerate(labels):
        m = g == lab
        tj, wj, dj = t[m], w[m], d_all[m]
        oj = np.argsort(tj)
        sj = np.concatenate([np.cumsum(wj[oj][::-1])[::-1], [0.0]])
        Nk[j] = sj[np.searchsorted(tj[oj], ut, side="left")]
        ev = dj > 0
        Dk[j] = np.bincount(np.searchsorted(ut, tj[ev]), weights=dj[ev], minlength=ut.size)
    if weighting == "logrank":
        W = np.ones(ut.size)
    elif weighting == "wilcoxon":
        W = N.copy()
    elif weighting == "fh":
        s = np.cumprod(1 - np.where(N > 0, D / N, 0.0))
        s_prev = np.concatenate([[1.0], s[:-1]])
        W = s_prev**p * (1 - s_prev) ** q
    else:
        raise ValueError("weighting must be 'logrank', 'wilcoxon' or 'fh'")
    with np.errstate(divide="ignore", invalid="ignore"):
        E = np.where(N > 0, Nk * D / N, 0.0)
        U = np.sum(W * (Dk - E), axis=1)
        fac = np.where(N > 1, D * (N - D) / (N**2 * (N - 1)), 0.0)
    V = np.zeros((k, k))
    for f in range(ut.size):
        if N[f] <= 0:
            continue
        nk = Nk[:, f]
        V += W[f] ** 2 * fac[f] * (np.diag(nk * N[f]) - np.outer(nk, nk))
    Ur, Vr = U[:-1], V[:-1, :-1]
    stat = float(Ur @ np.linalg.pinv(Vr) @ Ur)
    df = k - 1
    return LogRankResult(stat, df, float(stats.chi2.sf(stat, df)), labels, Dk.sum(axis=1),
                         (W * 0 + E).sum(axis=1), weighting, {"p": p, "q": q})


def pairwise_logrank(time, event, group, correction: str = "holm", **kwargs) -> pd.DataFrame:
    """All pairwise log-rank tests, with Holm's correction for multiple testing."""
    t, e, _ = check_surv(time, event)
    g = np.asarray(group)
    labels = list(pd.unique(g))
    rows = []
    for a in range(len(labels)):
        for b in range(a + 1, len(labels)):
            m = (g == labels[a]) | (g == labels[b])
            r = logrank_test(t[m], e[m], g[m], **kwargs)
            rows.append({"group_a": labels[a], "group_b": labels[b], "statistic": r.statistic, "p_value": r.p_value})
    out = pd.DataFrame(rows)
    if len(out) and correction == "holm":
        out["p_adjusted"] = holm(out["p_value"].to_numpy())
    elif len(out) and correction == "bonferroni":
        out["p_adjusted"] = np.minimum(1.0, out["p_value"] * len(out))
    return out


def bootstrap_band(statistic: Callable[[np.ndarray], np.ndarray], n: int, n_boot: int = 200,
                   alpha: float = 0.05, sample_size: int | None = None, random_state=None,
                   grid: Sequence[float] | None = None):
    r"""Percentile bootstrap band of a curve-valued statistic.

    ``statistic(idx)`` receives the indices of a bootstrap sample (``sample_size``
    units drawn with replacement from ``range(n)``; default ``n``) and returns the
    curve on a fixed grid. Returns ``(lower, upper, draws)`` with the
    :math:`\alpha/2` and :math:`1-\alpha/2` pointwise percentiles (Efron and
    Tibshirani, 1993), as used for the time-dependent confidence functions of
    Csalódi et al. (2024).
    """
    rng = as_rng(random_state)
    m = n if sample_size is None else int(sample_size)
    draws = np.vstack([np.asarray(statistic(rng.integers(0, n, m)), dtype=float) for _ in range(n_boot)])
    lo = np.nanpercentile(draws, 100 * alpha / 2, axis=0)
    hi = np.nanpercentile(draws, 100 * (1 - alpha / 2), axis=0)
    return lo, hi, draws
