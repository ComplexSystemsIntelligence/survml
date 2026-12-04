r"""Performance measures of survival predictions under censoring.

* :func:`concordance_index` — Harrell's C (Harrell et al., 1982), the share of
  comparable pairs ordered correctly by a risk score;
* :func:`uno_concordance` — Uno's C with inverse-probability-of-censoring
  weights up to a horizon :math:`\tau` (Uno et al., 2011, Stat. Med. 30:
  1105–1117), which does not depend on the censoring distribution;
* :func:`brier_score` and :func:`integrated_brier_score` — the IPCW Brier
  score of predicted survival probabilities (Graf et al., 1999, Stat. Med. 18:
  2529–2545);
* :func:`d_calibration` — distribution calibration of individual survival
  curves (Haider et al., 2020, J. Mach. Learn. Res. 21(85): 1–63): the
  predicted survival probabilities at the observed times are uniform when the
  curves are calibrated; censored subjects are spread over the bins below
  their probability.
"""

from __future__ import annotations

import numpy as np
from scipy import stats

from ._utils import check_surv, step_eval
from .core import KaplanMeier

__all__ = ["concordance_index", "uno_concordance", "brier_score", "integrated_brier_score", "d_calibration"]


def concordance_index(time, event, risk) -> float:
    """Harrell's C: pairs with :math:`t_i<t_j`, :math:`\\delta_i=1`; ties in risk count 1/2."""
    t, e, _ = check_surv(time, event)
    r = np.asarray(risk, dtype=float)
    d = e > 0
    num = den = 0.0
    order = np.argsort(t)
    t, d, r = t[order], d[order], r[order]
    for i in np.nonzero(d)[0]:
        later = t > t[i]
        den += later.sum()
        num += np.sum(r[i] > r[later]) + 0.5 * np.sum(r[i] == r[later])
    return float(num / den) if den else float("nan")


def _censoring_km(time_train, event_train):
    t, e, _ = check_surv(time_train, event_train)
    return KaplanMeier().fit(t, (e == 0).astype(int))


def uno_concordance(time, event, risk, tau: float | None = None, time_train=None, event_train=None) -> float:
    r"""Uno's IPCW concordance up to ``tau``; the censoring curve is fitted on the training data if given."""
    t, e, _ = check_surv(time, event)
    r = np.asarray(risk, dtype=float)
    G = _censoring_km(time if time_train is None else time_train, event if event_train is None else event_train)
    tau = np.max(t) if tau is None else tau
    Gt = step_eval(G.timeline_, G.survival_, np.nextafter(t, -np.inf))
    num = den = 0.0
    for i in np.nonzero((e > 0) & (t < tau))[0]:
        if Gt[i] <= 0:
            continue
        w = 1.0 / Gt[i] ** 2
        later = t > t[i]
        den += w * later.sum()
        num += w * (np.sum(r[i] > r[later]) + 0.5 * np.sum(r[i] == r[later]))
    return float(num / den) if den else float("nan")


def brier_score(time, event, survival_pred, times, time_train=None, event_train=None) -> np.ndarray:
    r"""IPCW Brier score at ``times``.

    ``survival_pred`` has shape (n, len(times)): :math:`\hat S(t_k\mid\mathbf x_i)`.
    """
    t, e, _ = check_surv(time, event)
    S = np.atleast_2d(np.asarray(survival_pred, dtype=float))
    times = np.atleast_1d(np.asarray(times, dtype=float))
    G = _censoring_km(time if time_train is None else time_train, event if event_train is None else event_train)
    Gt = step_eval(G.timeline_, G.survival_, np.nextafter(t, -np.inf))
    out = np.empty(times.size)
    for k, s in enumerate(times):
        Gs = step_eval(G.timeline_, G.survival_, [s])[0]
        died = (t <= s) & (e > 0)
        alive = t > s
        with np.errstate(divide="ignore", invalid="ignore"):
            term = np.where(died, S[:, k] ** 2 / np.where(Gt > 0, Gt, np.inf), 0.0) + \
                np.where(alive, (1 - S[:, k]) ** 2 / (Gs if Gs > 0 else np.inf), 0.0)
        out[k] = np.mean(term)
    return out


def integrated_brier_score(time, event, survival_pred, times, **kwargs) -> float:
    """Brier score integrated over ``times`` (trapezoidal rule) and divided by the range."""
    times = np.asarray(times, dtype=float)
    bs = brier_score(time, event, survival_pred, times, **kwargs)
    return float(np.trapezoid(bs, times) / (times[-1] - times[0]))


def d_calibration(time, event, survival_at_time, n_bins: int = 10) -> dict:
    r"""D-calibration test of individual survival curves.

    ``survival_at_time`` holds :math:`\hat S(t_i\mid\mathbf x_i)` of every subject at its own
    observed time. Returns the bin proportions, the :math:`\chi^2` statistic with
    ``n_bins - 1`` degrees of freedom and its p-value (calibrated: large p).
    """
    t, e, _ = check_surv(time, event)
    s = np.clip(np.asarray(survival_at_time, dtype=float), 0, 1)
    edges = np.linspace(0, 1, n_bins + 1)
    counts = np.zeros(n_bins)
    for si, di in zip(s, e > 0):
        b = min(int(np.searchsorted(edges, si, side="right") - 1), n_bins - 1)
        if di:
            counts[b] += 1
        elif si <= 0:
            counts[0] += 1
        else:
            # uncensored mass below s spread uniformly: bin b gets (s - lower_b)/s, lower bins 1/(n_bins s)
            counts[b] += (si - edges[b]) / si
            counts[:b] += (edges[1] - edges[0]) / si
    n = t.size
    exp_ = n / n_bins
    chi2 = float(np.sum((counts - exp_) ** 2 / exp_))
    return {"proportions": counts / n, "statistic": chi2, "df": n_bins - 1,
            "p_value": float(stats.chi2.sf(chi2, n_bins - 1))}
