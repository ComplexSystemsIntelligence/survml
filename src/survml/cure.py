r"""Mixture cure models: a cured fraction that never experiences the event.

When follow-up is long and the Kaplan–Meier curve levels off above zero, part
of the population is *cured* (or immune, or loyal): it will never fail. The
mixture cure model (Boag, 1949; Farewell, 1982, Biometrics 38: 1041–1046;
Peng and Dear, 2000, Biometrics 56: 237–243; Sy and Taylor, 2000, Biometrics
56: 227–236; review: Amico and Van Keilegom, 2018, Annu. Rev. Stat. Appl. 5:
311–342) writes the population survival as

.. math:: S(t\mid\mathbf z,\mathbf x)=1-\pi(\mathbf z)+\pi(\mathbf z)\,S_u(t\mid\mathbf x),

with the *incidence* :math:`\pi(\mathbf z)=1/(1+e^{-\mathbf z^\top\boldsymbol\gamma})`
(probability of being susceptible, logistic) and the *latency* :math:`S_u`, the
survival of the susceptible subjects, here a Weibull proportional hazards model
:math:`S_u(t\mid\mathbf x)=\exp[-(t/\theta)^\beta e^{\mathbf x^\top\boldsymbol\eta}]`.

The EM algorithm treats the cure status as missing: the E-step gives the
posterior probability of susceptibility

.. math:: w_i=\delta_i+(1-\delta_i)\frac{\pi_i S_u(t_i)}{1-\pi_i+\pi_i S_u(t_i)},

and the M-step fits a weighted logistic regression (incidence) and a weighted
censored Weibull regression (latency). Standard errors come from the observed
information of the marginal likelihood (numerical Hessian). The model is a
close relative of the cluster-weighted mixtures of :mod:`survml.mixture`: two
components, one of them with an infinite survival time.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import optimize, stats

from ._utils import as_frame, check_surv

__all__ = ["MixtureCure"]


def _sigmoid(x):
    return 0.5 * (1 + np.tanh(0.5 * x))


class MixtureCure:
    r"""Logistic–Weibull mixture cure model fitted by EM.

    Parameters
    ----------
    max_iter, tol : int, float
        EM stopping rule (relative change of the marginal log-likelihood).
    conf_level : float

    Attributes
    ----------
    incidence_ : Series
        :math:`\boldsymbol\gamma` (``intercept`` first).
    latency_ : Series
        :math:`\log\theta`, :math:`\log\beta` and :math:`\boldsymbol\eta`.
    summary_ : DataFrame
        Estimates, standard errors, z and p-values of both parts.
    cure_fraction_ : float
        Mean of :math:`1-\pi(\mathbf z_i)` over the sample.
    """

    def __init__(self, max_iter: int = 500, tol: float = 1e-9, conf_level: float = 0.95):
        self.max_iter = max_iter
        self.tol = tol
        self.conf_level = conf_level

    @staticmethod
    def _design(X, n):
        if X is None:
            return np.zeros((n, 0)), []
        F = as_frame(X, "x")
        return F.to_numpy(dtype=float), [str(c) for c in F.columns]

    def _unpack(self, p):
        q = self._Zi.shape[1]
        g = p[:q]
        lt, lb = p[q], p[q + 1]
        eta = p[q + 2:]
        return g, lt, lb, eta

    def _parts(self, p):
        g, lt, lb, eta = self._unpack(p)
        pi = _sigmoid(self._Zi @ g)
        beta = np.exp(lb)
        H = (self._t / np.exp(lt)) ** beta * np.exp(self._Xl @ eta)
        logh = np.log(beta) - lt + (beta - 1) * (np.log(np.maximum(self._t, 1e-300)) - lt) + self._Xl @ eta
        return pi, H, logh

    def _marginal_loglik(self, p):
        pi, H, logh = self._parts(p)
        d = self._d
        Su = np.exp(-H)
        with np.errstate(divide="ignore"):
            ll = np.where(d > 0, np.log(pi) + logh - H, np.log(1 - pi + pi * Su))  # not a sum: 0 * (-inf) is NaN
        return float(np.sum(ll))

    def fit(self, time, event, Z=None, X=None):
        """Fit with incidence covariates ``Z`` and latency covariates ``X`` (either may be ``None``)."""
        t, e, _ = check_surv(time, event)
        self._t = np.maximum(t, 1e-12)
        self._d = (e > 0).astype(float)
        n = t.size
        self._raw_Z = None if Z is None else as_frame(Z, "x")
        self._raw_X = None if X is None else as_frame(X, "x")
        Zr, self.incidence_names_ = self._design(Z, n)
        Xr, self.latency_names_ = self._design(X, n)
        self._zm, self._zs = (Zr.mean(0), Zr.std(0) + 1e-12) if Zr.shape[1] else (0, 1)
        self._xm, self._xs = (Xr.mean(0), Xr.std(0) + 1e-12) if Xr.shape[1] else (0, 1)
        self._Zi = np.column_stack([np.ones(n), (Zr - self._zm) / self._zs])
        self._Xl = (Xr - self._xm) / self._xs if Xr.shape[1] else np.zeros((n, 0))
        q, r = self._Zi.shape[1], self._Xl.shape[1]
        p = np.zeros(q + 2 + r)
        p[0] = 1.0
        p[q] = np.log(np.median(self._t[self._d > 0])) if self._d.any() else 0.0
        ll_old = -np.inf
        for it in range(self.max_iter):
            pi, H, logh = self._parts(p)
            Su = np.exp(-H)
            w = self._d + (1 - self._d) * pi * Su / np.maximum(1 - pi + pi * Su, 1e-300)
            # incidence: weighted logistic with fractional responses
            g0 = p[:q]

            def nll_inc(g):
                eta = self._Zi @ g
                return -np.sum(w * eta - np.logaddexp(0, eta))

            def grad_inc(g):
                return -self._Zi.T @ (w - _sigmoid(self._Zi @ g))

            p[:q] = optimize.minimize(nll_inc, g0, jac=grad_inc, method="BFGS").x

            def nll_lat(v):
                pp = p.copy()
                pp[q:] = v
                _, H2, logh2 = self._parts(pp)
                return -np.sum(self._d * (logh2 - H2) - (1 - self._d) * w * H2)

            p[q:] = optimize.minimize(nll_lat, p[q:], method="BFGS").x
            ll = self._marginal_loglik(p)
            if abs(ll - ll_old) < self.tol * (1 + abs(ll)):
                break
            ll_old = ll
        self.n_iter_ = it + 1
        self.loglik_ = ll
        self._p = p
        # observed information of the marginal likelihood
        Hm = _num_hessian(self._marginal_loglik, p)
        try:
            cov = np.linalg.inv(-Hm)
        except np.linalg.LinAlgError:
            cov = np.linalg.pinv(-Hm)
        se = np.sqrt(np.clip(np.diag(cov), 0, None))
        # back-transform the standardized covariates
        g, lt, lb, eta = self._unpack(p)
        gse, ese = se[:q], se[q + 2:]
        names_inc = ["intercept"] + self.incidence_names_
        lab_inc = [f"incidence: {v}" for v in names_inc]
        lab_lat = [f"latency: {v}" for v in ["log(scale)", "log(shape)"] + self.latency_names_]
        g_raw = g.copy()
        if q > 1:
            g_raw[1:] = g[1:] / self._zs
            g_raw[0] = g[0] - np.sum(g[1:] * self._zm / self._zs)
            gse = gse.copy()
            gse[1:] = gse[1:] / self._zs
        eta_raw = eta / self._xs if r else eta
        ese_raw = ese / self._xs if r else ese
        lt_raw = lt + (np.sum(eta * self._xm / self._xs) / np.exp(lb) if r else 0.0)
        self.incidence_ = pd.Series(g_raw, index=names_inc)
        self.latency_ = pd.Series(np.concatenate([[lt_raw, lb], eta_raw]),
                                  index=["log(scale)", "log(shape)"] + self.latency_names_)
        est = np.concatenate([g_raw, [lt_raw, lb], eta_raw])
        ses = np.concatenate([gse, se[q:q + 2], ese_raw])
        if q > 1:  # intercept in raw units: delta method on g0 - sum(g_k m_k / s_k)
            a = np.concatenate([[1.0], -self._zm / self._zs])
            ses[0] = float(np.sqrt(max(a @ cov[:q, :q] @ a, 0.0)))
        z = est / ses
        part = ["incidence"] * q + ["latency"] * (2 + r)
        self.summary_ = pd.DataFrame({"part": part, "estimate": est, "se": ses, "z": z,
                                      "p": 2 * stats.norm.sf(np.abs(z))},
                                     index=lab_inc + lab_lat)
        self.summary_["odds ratio"] = np.nan
        self.summary_["hazard ratio"] = np.nan
        self.summary_.iloc[:q, self.summary_.columns.get_loc("odds ratio")] = np.exp(g_raw)
        if r:
            self.summary_.iloc[q + 2:, self.summary_.columns.get_loc("hazard ratio")] = np.exp(eta_raw)
        self.cure_fraction_ = float(np.mean(1 - _sigmoid(self._Zi @ g)))
        return self

    # ------------------------------------------------------------- prediction
    def _prep(self, Z, X, n):
        Zr, _ = self._design(Z, n)
        Xr, _ = self._design(X, n)
        Zi = np.column_stack([np.ones(n), (Zr - self._zm) / self._zs]) if Zr.shape[1] else np.ones((n, 1))
        Xl = (Xr - self._xm) / self._xs if Xr.shape[1] else np.zeros((n, 0))
        return Zi, Xl

    def cure_probability(self, Z=None, n: int | None = None) -> np.ndarray:
        """:math:`1-\\pi(\\mathbf z)` for every row of ``Z``."""
        n = len(Z) if Z is not None else (n or 1)
        Zi, _ = self._prep(Z, None, n)
        g, *_ = self._unpack(self._p)
        return 1 - _sigmoid(Zi @ g)

    def latency_survival(self, times, X=None, n: int | None = None) -> np.ndarray:
        """:math:`S_u(t\\mid\\mathbf x)` of the susceptible subjects, shape (n, len(times))."""
        n = len(X) if X is not None else (n or 1)
        _, Xl = self._prep(None, X, n)
        _, lt, lb, eta = self._unpack(self._p)
        tt = np.atleast_1d(np.asarray(times, dtype=float))
        return np.exp(-np.outer(np.exp(Xl @ eta), (tt / np.exp(lt)) ** np.exp(lb)))

    def survival_function(self, times, Z=None, X=None) -> np.ndarray:
        """Population survival :math:`1-\\pi+\\pi S_u(t)`, shape (n, len(times))."""
        n = len(Z) if Z is not None else (len(X) if X is not None else 1)
        if Z is None and X is None and self.incidence_names_ == [] and self.latency_names_ == []:
            n = 1
        cure = self.cure_probability(Z, n)
        return cure[:, None] + (1 - cure)[:, None] * self.latency_survival(times, X, n)

    def posterior_susceptible(self) -> np.ndarray:
        """E-step weights :math:`w_i` of the training subjects."""
        pi, H, _ = self._parts(self._p)
        Su = np.exp(-H)
        return self._d + (1 - self._d) * pi * Su / (1 - pi + pi * Su)


def _num_hessian(f, x, h=1e-4):
    k = x.size
    Hm = np.empty((k, k))
    for i in range(k):
        for j in range(i, k):
            ei = np.zeros(k)
            ej = np.zeros(k)
            ei[i] = h
            ej[j] = h
            v = (f(x + ei + ej) - f(x + ei - ej) - f(x - ei + ej) + f(x - ei - ej)) / (4 * h * h)
            Hm[i, j] = Hm[j, i] = v
    return Hm
