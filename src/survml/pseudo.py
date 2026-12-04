r"""Pseudo-observations: regression on survival probabilities, restricted means and cumulative incidences.

A censored outcome has no value for every subject, but an estimator
:math:`\hat\theta` computed from all subjects does. The jackknife
pseudo-observation of subject :math:`i`,

.. math:: \hat\theta_i = n\hat\theta-(n-1)\hat\theta_{-i},

behaves like an uncensored observation of :math:`\theta` for that subject
(Andersen, Klein and Rosthøj, 2003, Biometrika 90: 15–27; Andersen and Perme,
2010, Stat. Methods Med. Res. 19: 71–99). Generalized estimating equations on
the pseudo-observations then give regression models for quantities with no
partial likelihood of their own: survival at fixed times, restricted mean
survival time, cumulative incidence of competing risks.

The leave-one-out Kaplan–Meier curves are computed in closed form for all
subjects at once.
"""

from __future__ import annotations

from typing import Sequence

import numpy as np
import pandas as pd
from scipy import optimize, stats

from ._utils import as_frame, check_surv
from .core import AalenJohansen, survival_table

__all__ = ["pseudo_observations", "PseudoRegression"]


def _loo_km(t, e, grid):
    """Leave-one-out KM survival at ``grid`` for every subject, shape (n, len(grid)), and full KM."""
    tab = survival_table(t, (e > 0).astype(int))
    tf = tab["time"].to_numpy()
    N = tab["at_risk"].to_numpy()
    d = tab["events"].to_numpy()
    full = np.log(np.clip(1 - d / N, 1e-300, None))
    # subject i is in the risk set of t_f iff t_i >= t_f, and contributes an event at t_i
    in_risk = t[:, None] >= tf[None, :]
    ev_here = (t[:, None] == tf[None, :]) & (e[:, None] > 0)
    Nm = N[None, :] - in_risk
    dm = d[None, :] - ev_here
    with np.errstate(divide="ignore", invalid="ignore"):
        loo = np.where(Nm > 0, np.log(np.clip(1 - dm / Nm, 1e-300, None)), 0.0)
    loo = np.where(np.isfinite(loo), loo, -700)
    cum_loo = np.cumsum(loo, axis=1)
    cum_full = np.cumsum(full)
    idx = np.searchsorted(tf, grid, side="right") - 1
    S_loo = np.where(idx[None, :] >= 0, np.exp(cum_loo[:, np.clip(idx, 0, None)]), 1.0)
    S_full = np.where(idx >= 0, np.exp(cum_full[np.clip(idx, 0, None)]), 1.0)
    return S_loo, S_full


def pseudo_observations(time, event, kind: str = "survival", times: Sequence[float] | None = None,
                        tau: float | None = None, cause: int = 1, n_grid: int = 400) -> np.ndarray:
    r"""Jackknife pseudo-observations.

    Parameters
    ----------
    kind : {"survival", "rmst", "cif"}
        :math:`S(t)` at ``times``, :math:`\int_0^\tau S(u)du`, or the cumulative
        incidence of ``cause`` at ``times`` (Aalen–Johansen).
    times : sequence of float
        Evaluation times (``survival`` and ``cif``).
    tau : float
        Restriction time of ``rmst``.

    Returns
    -------
    ndarray
        Shape (n, len(times)) for ``survival`` and ``cif``, (n,) for ``rmst``.
    """
    t, e, _ = check_surv(time, event)
    n = t.size
    if kind == "survival":
        g = np.atleast_1d(np.asarray(times, dtype=float))
        S_loo, S = _loo_km(t, e, g)
        return n * S[None, :] - (n - 1) * S_loo
    if kind == "rmst":
        if tau is None:
            raise ValueError("tau is needed for kind='rmst'")
        # exact integral of the step functions: evaluate at the event times below tau
        tf = np.unique(np.concatenate([[0.0], t[(t < tau)], [tau]]))
        S_loo, S = _loo_km(t, e, tf[:-1])
        w = np.diff(tf)
        return n * (S @ w) - (n - 1) * (S_loo @ w)
    if kind == "cif":
        g = np.atleast_1d(np.asarray(times, dtype=float))
        full = AalenJohansen().fit(t, e).predict(g, cause)
        out = np.empty((n, g.size))
        mask = np.ones(n, dtype=bool)
        for i in range(n):
            mask[i] = False
            out[i] = n * full - (n - 1) * AalenJohansen().fit(t[mask], e[mask]).predict(g, cause)
            mask[i] = True
        return out
    raise ValueError("kind must be 'survival', 'rmst' or 'cif'")


_LINKS = {
    "identity": (lambda x: x, lambda x: np.ones_like(x)),
    "log": (np.exp, np.exp),
    "logit": (lambda x: 1 / (1 + np.exp(-x)), lambda x: np.exp(-x) / (1 + np.exp(-x)) ** 2),
    # cloglog for survival probabilities: S = exp(-exp(eta))
    "cloglog": (lambda x: np.exp(-np.exp(x)), lambda x: -np.exp(x - np.exp(x))),
    # cloglog for cumulative incidences: F = 1 - exp(-exp(eta)) (Fine-Gray-type model)
    "cloglog_cif": (lambda x: 1 - np.exp(-np.exp(x)), lambda x: np.exp(x - np.exp(x))),
}


class PseudoRegression:
    r"""Generalized estimating equations on pseudo-observations.

    :math:`E[\hat\theta_i\mid\mathbf x_i]=g^{-1}(\mathbf x_i^\top\boldsymbol\beta)` with an
    independence working correlation and the sandwich variance. With several
    evaluation times every time gets its own intercept (``t=<time>`` columns)
    and subjects are the clusters of the sandwich.

    Parameters
    ----------
    kind : {"survival", "rmst", "cif"}
    times : sequence of float, optional
    tau : float, optional
    cause : int
    link : {"identity", "log", "logit", "cloglog"}
        ``"cloglog"`` gives a proportional hazards model for survival
        probabilities, :math:`S=\exp(-e^{\eta})`, and a proportional subdistribution
        hazards model for cumulative incidences, :math:`F=1-\exp(-e^{\eta})`;
        ``"log"`` for RMST gives ratios of restricted means.
    conf_level : float
    """

    def __init__(self, kind: str = "rmst", times: Sequence[float] | None = None, tau: float | None = None,
                 cause: int = 1, link: str = "identity", conf_level: float = 0.95):
        self.kind = kind
        self.times = times
        self.tau = tau
        self.cause = cause
        self.link = link
        self.conf_level = conf_level

    def fit(self, X, time, event, pseudo: np.ndarray | None = None):
        Xf = as_frame(X, "x")
        names = [str(c) for c in Xf.columns]
        Z = Xf.to_numpy(dtype=float)
        n = Z.shape[0]
        po = pseudo if pseudo is not None else pseudo_observations(time, event, self.kind, self.times, self.tau,
                                                                   self.cause)
        po = np.asarray(po, dtype=float)
        if po.ndim == 1:
            po = po[:, None]
        T = po.shape[1]
        if T == 1:
            D = np.column_stack([np.ones(n), Z])
            cols = ["intercept"] + names
            y = po[:, 0]
            cluster = np.arange(n)
        else:
            tl = list(np.atleast_1d(self.times))
            D = np.vstack([np.column_stack([np.eye(T)[k][None, :].repeat(n, 0), Z]) for k in range(T)])
            cols = [f"t={tl[k]:g}" for k in range(T)] + names
            y = po.T.ravel()
            cluster = np.tile(np.arange(n), T)
        self.link_ = "cloglog_cif" if (self.link == "cloglog" and self.kind == "cif") else self.link
        inv, dinv = _LINKS[self.link_]
        start = np.zeros(D.shape[1])
        if self.link == "identity":
            start = np.linalg.lstsq(D, y, rcond=None)[0]
        res = optimize.least_squares(lambda b: inv(D @ b) - y, start, method="lm" if D.shape[0] > D.shape[1] else "trf")
        b = res.x
        eta = D @ b
        G = dinv(eta)[:, None] * D  # d mu / d beta
        r = y - inv(eta)
        A = G.T @ G
        U = np.zeros((n, D.shape[1]))
        np.add.at(U, cluster, G * r[:, None])
        Ainv = np.linalg.pinv(A)
        V = Ainv @ (U.T @ U) @ Ainv
        se = np.sqrt(np.diag(V))
        z = stats.norm.ppf(0.5 + self.conf_level / 2)
        zs = b / se
        self.coef_ = pd.Series(b, index=cols)
        self.covariance_ = pd.DataFrame(V, index=cols, columns=cols)
        self.summary_ = pd.DataFrame({"coef": b, "se": se, "z": zs, "p": 2 * stats.norm.sf(np.abs(zs)),
                                      "lower": b - z * se, "upper": b + z * se}, index=cols)
        if self.link in ("log",):
            self.summary_["exp(coef)"] = np.exp(b)
        self.pseudo_ = po
        self.feature_names_ = names
        return self

    def predict(self, X) -> np.ndarray:
        """Predicted quantity per subject (and evaluation time)."""
        Z = as_frame(X, "x")[self.feature_names_].to_numpy(dtype=float)
        inv, _ = _LINKS[self.link_]
        b = self.coef_.to_numpy()
        p = len(self.feature_names_)
        icpt = b[:-p] if p else b
        return inv(icpt[None, :] + (Z @ b[-p:])[:, None] if p else icpt[None, :].repeat(Z.shape[0], 0)).squeeze()
