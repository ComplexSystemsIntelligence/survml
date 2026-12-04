r"""Competing-risks regression: the Fine–Gray proportional subdistribution hazards model.

When a subject can fail from several causes, the probability of failing from
cause :math:`c` by time :math:`t` is the cumulative incidence
:math:`F_c(t\mid\mathbf x)`. Fine and Gray (1999, JASA 94: 496–509) model its
subdistribution hazard

.. math:: \lambda_c(t\mid\mathbf x)=\lambda_{c,0}(t)\exp(\mathbf x^\top\boldsymbol\beta),\qquad
          F_c(t\mid\mathbf x)=1-\exp\bigl[-\Lambda_{c,0}(t)e^{\mathbf x^\top\boldsymbol\beta}\bigr],

so that :math:`\exp(\beta_k)` is a subdistribution hazard ratio that acts directly
on the cumulative incidence. Subjects who failed from a competing cause stay in
the risk set with the inverse-probability-of-censoring weight
:math:`w_i(u)=\hat G(u-)/\hat G(\min(u,T_i)-)`, where :math:`\hat G` is the
Kaplan–Meier curve of the censoring times. The estimator maximizes the weighted
partial likelihood (Breslow ties) by Newton–Raphson; the baseline cumulative
subdistribution hazard is the weighted Breslow estimator.

Neither :mod:`lifelines` nor :mod:`sksurv` fits this model; survml's version
is checked against simulation from the Fine–Gray design and against the
Aalen–Johansen estimator (which it reproduces without covariates).

The robust (sandwich) variance uses the score residuals of the weighted
partial likelihood and treats :math:`\hat G` as known, which ignores a usually
small term of the exact variance of Fine and Gray.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

from ._utils import as_frame, check_surv, step_eval
from .core import KaplanMeier

__all__ = ["FineGray"]


class FineGray:
    """Fine–Gray proportional subdistribution hazards regression.

    Parameters
    ----------
    cause : int
        Cause of interest (event code).
    penalizer : float
        Ridge penalty :math:`\\tfrac12\\,\\mathrm{penalizer}\\,\\|\\beta\\|^2` (stabilizes
        separated data; 0 = maximum likelihood).
    max_iter, tol : int, float
        Newton–Raphson stopping rule.
    conf_level : float

    Attributes
    ----------
    coef_ : ndarray
    se_, robust_se_ : ndarray
        Model-based and sandwich standard errors.
    summary_ : DataFrame
        Coefficients, subdistribution hazard ratios, robust SE, z, p and CI.
    baseline_ : DataFrame
        Event times and :math:`\\hat\\Lambda_{c,0}`.
    """

    def __init__(self, cause: int = 1, penalizer: float = 0.0, max_iter: int = 50, tol: float = 1e-9,
                 conf_level: float = 0.95):
        self.cause = cause
        self.penalizer = penalizer
        self.max_iter = max_iter
        self.tol = tol
        self.conf_level = conf_level

    def _weights_matrix(self, t, e, ut):
        """Risk-set weights w_i(u) for every event time u (K × n)."""
        cens = KaplanMeier().fit(t, (e == 0).astype(int))
        # G(u-) : value just before u
        G_minus = lambda u: step_eval(cens.timeline_, cens.survival_, np.nextafter(u, -np.inf))  # noqa: E731
        Gu = G_minus(ut)
        Gt = G_minus(t)
        W = np.zeros((ut.size, t.size))
        at_risk = t[None, :] >= ut[:, None]
        comp = (e[None, :] > 0) & (e[None, :] != self.cause) & (t[None, :] < ut[:, None])
        with np.errstate(divide="ignore", invalid="ignore"):
            ratio = np.where(Gt[None, :] > 0, Gu[:, None] / Gt[None, :], 0.0)
        W[at_risk] = 1.0
        W[comp] = np.minimum(ratio[comp], 1.0)
        return W

    def fit(self, X, time, event):
        """Fit the model. ``X``: covariates (array or DataFrame); ``event``: 0 censored, 1.. causes."""
        Xf = as_frame(X, "x")
        self.feature_names_ = [str(c) for c in Xf.columns]
        Z = Xf.to_numpy(dtype=float)
        t, e, _ = check_surv(time, event)
        self._mean = Z.mean(0)
        Zc = Z - self._mean
        ev = e == self.cause
        ut = np.unique(t[ev])
        W = self._weights_matrix(t, e, ut)
        D = np.vstack([np.bincount(np.searchsorted(ut, t[ev]), minlength=ut.size)]).ravel().astype(float)
        Dz = np.zeros((ut.size, Zc.shape[1]))
        np.add.at(Dz, np.searchsorted(ut, t[ev]), Zc[ev])
        p = Zc.shape[1]
        beta = np.zeros(p)
        ll_old = -np.inf
        for it in range(self.max_iter):
            eta = Zc @ beta
            r = np.exp(eta - eta.max())
            WR = W * r[None, :]
            S0 = WR.sum(1)
            S1 = WR @ Zc
            S2 = np.einsum("kn,ni,nj->kij", WR, Zc, Zc, optimize=True)
            ll = float(np.sum(Dz @ beta) - np.sum(D * (np.log(S0) + eta.max()))) - 0.5 * self.penalizer * beta @ beta
            xbar = S1 / S0[:, None]
            U = (Dz - D[:, None] * xbar).sum(0) - self.penalizer * beta
            I = np.einsum("k,kij->ij", D / S0, S2) - np.einsum("k,ki,kj->ij", D, xbar, xbar) \
                + self.penalizer * np.eye(p)
            step = np.linalg.solve(I, U)
            # step halving
            h = 1.0
            while h > 1e-6:
                nb = beta + h * step
                eta2 = Zc @ nb
                r2 = np.exp(eta2 - eta2.max())
                ll2 = float(np.sum(Dz @ nb) - np.sum(D * (np.log((W * r2[None, :]).sum(1)) + eta2.max()))) \
                    - 0.5 * self.penalizer * nb @ nb
                if ll2 >= ll - 1e-12:
                    break
                h /= 2
            beta = nb
            if abs(ll2 - ll_old) < self.tol * (1 + abs(ll2)) and np.max(np.abs(h * step)) < 1e-7:
                break
            ll_old = ll2
        self.n_iter_ = it + 1
        eta = Zc @ beta
        r = np.exp(eta)
        WR = W * r[None, :]
        S0 = WR.sum(1)
        S1 = WR @ Zc
        S2 = np.einsum("kn,ni,nj->kij", WR, Zc, Zc, optimize=True)
        xbar = S1 / S0[:, None]
        I = np.einsum("k,kij->ij", D / S0, S2) - np.einsum("k,ki,kj->ij", D, xbar, xbar) + self.penalizer * np.eye(p)
        Iinv = np.linalg.inv(I)
        # score residuals
        resid = np.zeros_like(Zc)
        pos = np.searchsorted(ut, t[ev])
        resid[ev] += Zc[ev] - xbar[pos]
        dlam = D / S0  # K
        resid -= r[:, None] * (np.einsum("kn,k,ni->ni", W, dlam, Zc) - np.einsum("kn,k,ki->ni", W, dlam, xbar))
        B = resid.T @ resid
        self.coef_ = beta
        self.loglik_ = ll2
        self.information_ = I
        self.covariance_ = Iinv
        self.robust_covariance_ = Iinv @ B @ Iinv
        self.se_ = np.sqrt(np.diag(Iinv))
        self.robust_se_ = np.sqrt(np.diag(self.robust_covariance_))
        self.baseline_ = pd.DataFrame({"time": ut, "cumhaz": np.cumsum(D / S0)})
        z = stats.norm.ppf(0.5 + self.conf_level / 2)
        zs = beta / self.robust_se_
        self.summary_ = pd.DataFrame({
            "coef": beta, "shr": np.exp(beta), "se(robust)": self.robust_se_, "se(model)": self.se_, "z": zs,
            "p": 2 * stats.norm.sf(np.abs(zs)), "shr lower": np.exp(beta - z * self.robust_se_),
            "shr upper": np.exp(beta + z * self.robust_se_)}, index=self.feature_names_)
        return self

    def predict_cif(self, X, times) -> np.ndarray:
        r""":math:`\hat F_c(t\mid\mathbf x)`, shape (n, len(times))."""
        Z = as_frame(X, "x")[self.feature_names_].to_numpy(dtype=float) - self._mean
        L0 = step_eval(self.baseline_["time"].to_numpy(), self.baseline_["cumhaz"].to_numpy(),
                       np.atleast_1d(times), left=0.0)
        return 1.0 - np.exp(-np.outer(np.exp(Z @ self.coef_), L0))

    def predict_risk(self, X) -> np.ndarray:
        """Linear predictor (higher = larger cumulative incidence)."""
        Z = as_frame(X, "x")[self.feature_names_].to_numpy(dtype=float) - self._mean
        return Z @ self.coef_
