r"""Cluster-weighted mixtures of local survival models (integrated survival analysis + EM clustering).

A heterogeneous population is a mixture of :math:`M` homogeneous local models,
each with its own survival dynamics and its own operating region in the space
of the explanatory variables (Csalódi, Bagyura and Abonyi, 2021, IEEE Access
9: 152288–152299; Csalódi, Birkner and Abonyi, 2021, Data 6: 125; Csalódi,
2024, PhD thesis, ch. 3). The joint density of a survival time :math:`t`,
continuous variables :math:`\mathbf x^c` and discrete variables
:math:`\mathbf x^d` is

.. math:: p(t,\mathbf x^c,\mathbf x^d)=\sum_{j=1}^M p(t\mid j)\,p(\mathbf x^c\mid j)\,p(\mathbf x^d\mid j)\,p(j),

with a parametric lifetime model :math:`p(t\mid j)` (Weibull by default, see
:mod:`survml.distributions`), a multivariate Gaussian :math:`p(\mathbf x^c\mid j)`
with centre :math:`\mathbf v_j` and covariance :math:`\mathbf F_j`, and
independent categorical :math:`p(x^d_q\mid j)`. The parameters are estimated by
expectation–maximization; the posterior memberships

.. math:: p(j\mid t_n,\mathbf x_n)=\frac{p(t_n\mid j)p(\mathbf x^c_n\mid j)p(\mathbf x^d_n\mid j)p(j)}{\sum_l p(t_n\mid l)p(\mathbf x^c_n\mid l)p(\mathbf x^d_n\mid l)p(l)}

form a soft clustering of the subjects by the similarity of their survival
*and* their covariates. With a diagonal covariance each cluster is a
Takagi–Sugeno fuzzy rule whose antecedents are Gaussian membership functions
:math:`A_{j,i}(x_i)=\exp[-\tfrac12(x_i-v_{j,i})^2/\sigma_{j,i}^2]` and whose
consequent is the local survival function (:meth:`ClusterWeightedSurvival.to_rules`).

Additions of survml (new)
-------------------------
* **Censoring in the likelihood.** The time factor is
  :math:`p(t_n\mid j)=f_j(t_n)^{\delta_n}S_j(t_n)^{1-\delta_n}`; without censoring
  it is the density of the original method and the Weibull M-step reduces to
  its closed-form updates (3.15)–(3.16).
* Interchangeable local models (Weibull, exponential, log-normal, log-logistic).
* Prediction for new subjects without an observed time: the gate
  :math:`p(j\mid\mathbf x)` and the mixture survival
  :math:`S(t\mid\mathbf x)=\sum_j p(j\mid\mathbf x)S_j(t)`.
* Several random restarts, a covariance floor, exact parameter counts for AIC
  and BIC, and weighted Kaplan–Meier validation of every cluster.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass
from typing import Sequence

import numpy as np
import pandas as pd
from scipy import linalg

from ._utils import as_frame, as_rng, check_surv, logsumexp
from .core import KaplanMeier
from .distributions import get_distribution

__all__ = ["ClusterWeightedSurvival", "select_n_components", "FuzzyRule"]


@dataclass
class FuzzyRule:
    """One rule of the fuzzy rule base read from a fitted mixture."""

    cluster: int
    weight: float
    antecedents: list  # (variable, centre, sigma)
    discrete: dict  # variable -> {level: probability}
    scale: float
    shape: float
    distribution: str

    def __str__(self) -> str:
        parts = [f"{v} is A{self.cluster + 1}({c:.4g}, {s:.3g})" for v, c, s in self.antecedents]
        for v, probs in self.discrete.items():
            top = max(probs, key=probs.get)
            parts.append(f"{v} = {top} (p={probs[top]:.2f})")
        ante = " and ".join(parts) if parts else "TRUE"
        if self.distribution == "weibull":
            cons = f"S(t) = exp(-(t/{self.scale:.4g})^{self.shape:.3g})"
        else:
            cons = f"S(t) = {self.distribution}(scale={self.scale:.4g}, shape={self.shape:.3g})"
        return f"R{self.cluster + 1}: IF {ante} THEN {cons}  [w = {self.weight:.3f}]"


class ClusterWeightedSurvival:
    r"""Mixture of local parametric survival models with Gaussian and categorical gates.

    Parameters
    ----------
    n_components : int
        Number of clusters (local models) :math:`M`.
    distribution : {"weibull", "exponential", "lognormal", "loglogistic"}
        Family of the local survival models.
    covariance : {"full", "diag"}
        Covariance of the continuous gate. ``"diag"`` gives the fuzzy rule
        base exactly; ``"full"`` is the multivariate model of the IEEE Access
        paper, whose fuzzy reading uses the variances only.
    max_iter, tol : int, float
        Stopping rule of the EM iterations (relative change of the log-likelihood).
    n_init : int
        Number of restarts; the solution with the largest likelihood is kept.
    init : {"kmeans", "random"}
        Initial memberships: k-means on the standardized :math:`[\log t,\mathbf x^c]`
        (random seeds per restart) or random Dirichlet memberships.
    reg_covar : float
        Added to the diagonal of every covariance (relative to the variances).
    smoothing : float
        Additive smoothing of the categorical probabilities.
    random_state : int or Generator, optional

    Attributes
    ----------
    weights_ : ndarray, shape (M,)
        :math:`p(j)`.
    scales_, shapes_ : ndarray
        Parameters of the local survival models.
    means_, covariances_ : ndarray
        :math:`\mathbf v_j` and :math:`\mathbf F_j` (``None`` without continuous variables).
    discrete_probs_ : dict
        ``{variable: DataFrame (clusters × levels)}`` of :math:`p(x^d_q=z\mid j)`.
    responsibilities_ : ndarray, shape (N, M)
        Memberships :math:`p(j\mid t_n,\mathbf x_n)` of the training subjects.
    labels_ : ndarray
        Hard cluster labels.
    loglik_, aic_, bic_ : float
    n_parameters_ : int
    effective_events_ : ndarray
        Weighted number of events in every cluster; :meth:`fit` warns below two.
    history_ : list of float
        Log-likelihood after every iteration of the best restart.
    """

    def __init__(self, n_components: int = 2, distribution: str = "weibull", covariance: str = "full",
                 max_iter: int = 300, tol: float = 1e-7, n_init: int = 5, init: str = "kmeans",
                 reg_covar: float = 1e-3, smoothing: float = 1e-3, random_state=None):
        self.n_components = n_components
        self.distribution = distribution
        self.covariance = covariance
        self.max_iter = max_iter
        self.tol = tol
        self.n_init = n_init
        self.init = init
        self.reg_covar = reg_covar
        self.smoothing = smoothing
        self.random_state = random_state

    # ------------------------------------------------------------------ data
    def _prepare(self, Xc, Xd, fit=False):
        Xc = as_frame(Xc, "x")
        Xd = as_frame(Xd, "d")
        if fit:
            self.continuous_ = [] if Xc is None else [str(c) for c in Xc.columns]
            self.discrete_ = [] if Xd is None else [str(c) for c in Xd.columns]
            self.levels_ = {} if Xd is None else {str(c): list(pd.unique(Xd[c].astype(str))) for c in Xd.columns}
        xc = None if Xc is None else Xc.to_numpy(dtype=float)
        codes = None
        if Xd is not None:
            codes = np.column_stack([
                pd.Categorical(Xd[c].astype(str), categories=self.levels_[str(c)]).codes for c in Xd.columns])
        return xc, codes

    # ------------------------------------------------------- log densities
    def _log_gate(self, xc, codes):
        """:math:`\\log p(\\mathbf x^c|j)+\\log p(\\mathbf x^d|j)+\\log p(j)`, shape (N, M)."""
        n = (xc.shape[0] if xc is not None else codes.shape[0]) if (xc is not None or codes is not None) else None
        M = self.n_components
        out = np.tile(np.log(np.maximum(self.weights_, 1e-300)), (n if n is not None else 1, 1))
        if xc is not None and xc.shape[1] > 0:
            for j in range(M):
                out[:, j] += _gauss_logpdf(xc, self.means_[j], self.covariances_[j])
        if codes is not None:
            for q, var in enumerate(self.discrete_):
                P = self._logp_disc[var]  # (M, L)
                c = codes[:, q]
                ok = c >= 0
                out[ok] += P[:, c[ok]].T
        return out

    def _log_time(self, t, d):
        dist = self._dist
        return np.column_stack([dist.loglik_terms(t, d, self.scales_[j], self.shapes_[j])
                                for j in range(self.n_components)])

    # --------------------------------------------------------------- fitting
    def fit(self, time, event=None, Xc=None, Xd=None, weights=None):
        """Estimate the mixture by EM.

        Parameters
        ----------
        time : array-like, shape (N,)
            Survival times.
        event : array-like, optional
            1 = event, 0 = censored (default: all events).
        Xc : array-like or DataFrame, optional
            Continuous explanatory variables.
        Xd : array-like or DataFrame, optional
            Discrete (categorical) explanatory variables.
        weights : array-like, optional
            Case weights.
        """
        t, e, w = check_surv(time, event, weights)
        d = (e > 0).astype(float)
        self._dist = get_distribution(self.distribution)
        xc, codes = self._prepare(Xc, Xd, fit=True)
        rng = as_rng(self.random_state)
        best = None
        for _ in range(max(1, self.n_init)):
            R0 = self._initial_resp(t, xc, codes, rng)
            res = self._em(t, d, w, xc, codes, R0)
            if best is None or res["loglik"] > best["loglik"]:
                best = res
        for k, v in best["params"].items():
            setattr(self, k, v)
        self.responsibilities_ = best["R"]
        self.labels_ = best["R"].argmax(axis=1)
        self.loglik_ = best["loglik"]
        self.history_ = best["history"]
        self.n_iter_ = len(best["history"])
        self.converged_ = best["converged"]
        self.effective_events_ = (best["R"] * (w * d)[:, None]).sum(axis=0)
        few = np.flatnonzero(self.effective_events_ < 2)
        if few.size:
            warnings.warn(
                "fewer than two effective events in cluster " + ", ".join(str(j + 1) for j in few)
                + "; the lifetime parameters there are not determined by the data. Use fewer clusters.",
                UserWarning, stacklevel=2)
        self.n_samples_ = float(w.sum())
        self.n_parameters_ = self._count_parameters()
        self.aic_ = 2 * self.n_parameters_ - 2 * self.loglik_
        self.bic_ = np.log(self.n_samples_) * self.n_parameters_ - 2 * self.loglik_
        self._train = (t, d)
        return self

    def _initial_resp(self, t, xc, codes, rng):
        n, M = t.size, self.n_components
        if self.init == "random" or M == 1:
            return rng.dirichlet(np.ones(M), size=n)
        Z = [np.log(np.maximum(t, 1e-12))[:, None]]
        if xc is not None:
            Z.append(xc)
        if codes is not None:
            for q in range(codes.shape[1]):
                L = max(codes[:, q].max() + 1, 1)
                Z.append(np.eye(L)[np.clip(codes[:, q], 0, None)])
        Z = np.column_stack(Z)
        Z = (Z - Z.mean(0)) / np.where(Z.std(0) > 0, Z.std(0), 1)
        centers = Z[rng.choice(n, M, replace=False)]
        for _ in range(50):  # Lloyd iterations
            lab = ((Z[:, None, :] - centers[None]) ** 2).sum(-1).argmin(1)
            new = np.array([Z[lab == j].mean(0) if np.any(lab == j) else Z[rng.integers(n)] for j in range(M)])
            if np.allclose(new, centers):
                break
            centers = new
        R = np.full((n, M), 0.05 / max(M - 1, 1))
        R[np.arange(n), lab] = 0.95
        return R / R.sum(1, keepdims=True)

    def _mstep(self, t, d, w, xc, codes, R):
        M = self.n_components
        Rw = R * w[:, None]
        Nj = Rw.sum(0) + 1e-12
        p = {"weights_": Nj / Nj.sum()}
        sc, sh = np.empty(M), np.empty(M)
        for j in range(M):
            init = None if not hasattr(self, "scales_") else (self.scales_[j], self.shapes_[j])
            sc[j], sh[j] = self._dist.fit(t, d, Rw[:, j], init=init)
        p["scales_"], p["shapes_"] = sc, sh
        if xc is not None:
            nc = xc.shape[1]
            means = (Rw.T @ xc) / Nj[:, None]
            covs = np.empty((M, nc, nc))
            base_var = np.var(xc, axis=0) + 1e-12
            for j in range(M):
                D = xc - means[j]
                C = (Rw[:, j, None] * D).T @ D / Nj[j]
                if self.covariance == "diag":
                    C = np.diag(np.diag(C))
                covs[j] = C + np.diag(self.reg_covar * base_var + 1e-12)
            p["means_"], p["covariances_"] = means, covs
        else:
            p["means_"], p["covariances_"] = None, None
        logp = {}
        probs = {}
        if codes is not None:
            for q, var in enumerate(self.discrete_):
                L = len(self.levels_[var])
                cnt = np.zeros((M, L))
                c = codes[:, q]
                ok = c >= 0
                for j in range(M):
                    cnt[j] = np.bincount(c[ok], weights=Rw[ok, j], minlength=L)
                P = (cnt + self.smoothing) / (cnt.sum(1, keepdims=True) + self.smoothing * L)
                logp[var] = np.log(P)
                probs[var] = pd.DataFrame(P, index=[f"cluster {j + 1}" for j in range(M)], columns=self.levels_[var])
        p["_logp_disc"], p["discrete_probs_"] = logp, probs
        return p

    def _em(self, t, d, w, xc, codes, R):
        history, converged = [], False
        # the local fits start from the parameters of the previous iteration; those of an
        # earlier start or of an earlier fit must not leak into this one
        for k in ("scales_", "shapes_"):
            if hasattr(self, k):
                delattr(self, k)
        for k, v in self._mstep(t, d, w, xc, codes, R).items():
            setattr(self, k, v)
        prev = -np.inf
        for _ in range(self.max_iter):
            L = self._log_gate(xc, codes) + self._log_time(t, d) if (xc is not None or codes is not None) \
                else np.log(np.maximum(self.weights_, 1e-300))[None, :] + self._log_time(t, d)
            ll_n = logsumexp(L, axis=1)
            ll = float(np.sum(w * ll_n))
            history.append(ll)
            R = np.exp(L - ll_n[:, None])
            if np.isfinite(prev) and abs(ll - prev) <= self.tol * (abs(prev) + 1e-12):
                converged = True
                break
            prev = ll
            for k, v in self._mstep(t, d, w, xc, codes, R).items():
                setattr(self, k, v)
        params = {k: getattr(self, k) for k in ("weights_", "scales_", "shapes_", "means_", "covariances_",
                                                 "_logp_disc", "discrete_probs_")}
        return {"params": params, "R": R, "loglik": history[-1], "history": history, "converged": converged}

    def _count_parameters(self) -> int:
        M = self.n_components
        k = (M - 1) + M * self._dist.n_params
        nc = len(self.continuous_)
        if nc:
            k += M * nc + M * (nc if self.covariance == "diag" else nc * (nc + 1) // 2)
        for var in self.discrete_:
            k += M * (len(self.levels_[var]) - 1)
        return int(k)

    # ------------------------------------------------------------ inference
    def predict_proba(self, Xc=None, Xd=None, time=None, event=None) -> np.ndarray:
        r"""Cluster memberships.

        Without ``time`` the gate :math:`p(j\mid\mathbf x)\propto p(\mathbf x^c|j)p(\mathbf x^d|j)p(j)`
        (prediction for new subjects); with ``time`` (and ``event``) the full
        posterior :math:`p(j\mid t,\mathbf x)` of the E-step.
        """
        xc, codes = self._prepare(Xc, Xd)
        if xc is None and codes is None:
            n = 1 if time is None else np.size(time)
            L = np.tile(np.log(self.weights_), (n, 1))
        else:
            L = self._log_gate(xc, codes)
        if time is not None:
            t, e, _ = check_surv(time, event)
            L = L + self._log_time(t, (e > 0).astype(float))
        return np.exp(L - logsumexp(L, axis=1)[:, None])

    def predict(self, Xc=None, Xd=None, time=None, event=None) -> np.ndarray:
        """Hard cluster labels (argmax of :meth:`predict_proba`)."""
        return self.predict_proba(Xc, Xd, time, event).argmax(axis=1)

    def component_survival(self, times) -> np.ndarray:
        """:math:`S_j(t)` of the local models, shape (M, len(times))."""
        times = np.atleast_1d(np.asarray(times, dtype=float))
        return np.vstack([self._dist.sf(times, self.scales_[j], self.shapes_[j]) for j in range(self.n_components)])

    def survival_function(self, times, Xc=None, Xd=None) -> np.ndarray:
        r""":math:`S(t\mid\mathbf x)=\sum_j p(j\mid\mathbf x)S_j(t)`, shape (n, len(times))."""
        return self.predict_proba(Xc, Xd) @ self.component_survival(times)

    def population_survival(self, times) -> np.ndarray:
        """Marginal survival :math:`\\sum_j p(j)S_j(t)`."""
        return self.weights_ @ self.component_survival(times)

    def median_time(self, Xc=None, Xd=None, grid=None) -> np.ndarray:
        """Median survival time of the mixture for each subject (numerical inversion)."""
        if grid is None:
            hi = max(self._dist.ppf(0.999, s, b) for s, b in zip(self.scales_, self.shapes_))
            grid = np.linspace(0, hi, 4000)
        S = self.survival_function(grid, Xc, Xd)
        idx = (S <= 0.5).argmax(axis=1)
        return np.where((S <= 0.5).any(axis=1), grid[idx], np.inf)

    def score(self, time, event=None, Xc=None, Xd=None) -> float:
        """Mean log-likelihood of a (new) sample."""
        t, e, _ = check_surv(time, event)
        xc, codes = self._prepare(Xc, Xd)
        L = (self._log_gate(xc, codes) if (xc is not None or codes is not None)
             else np.log(self.weights_)[None, :]) + self._log_time(t, (e > 0).astype(float))
        return float(np.mean(logsumexp(L, axis=1)))

    def summary(self) -> pd.DataFrame:
        """One row per cluster: weight, survival parameters, median and mean time, gate centres."""
        rows = []
        for j in range(self.n_components):
            r = {"cluster": j + 1, "weight": self.weights_[j], "scale": self.scales_[j], "shape": self.shapes_[j],
                 "median": self._dist.median(self.scales_[j], self.shapes_[j]),
                 "mean": self._dist.mean(self.scales_[j], self.shapes_[j]),
                 "n_hard": int(np.sum(self.labels_ == j))}
            for i, v in enumerate(self.continuous_):
                r[f"{v} centre"] = self.means_[j, i]
                r[f"{v} sigma"] = float(np.sqrt(self.covariances_[j, i, i]))
            rows.append(r)
        return pd.DataFrame(rows).set_index("cluster")

    # --------------------------------------------------------- interpretation
    def membership_function(self, variable, x, cluster: int) -> np.ndarray:
        r"""Gaussian membership :math:`A_{j,i}(x)=\exp[-\tfrac12(x-v_{j,i})^2/\sigma_{j,i}^2]`."""
        i = self.continuous_.index(str(variable))
        v = self.means_[cluster, i]
        s2 = self.covariances_[cluster, i, i]
        return np.exp(-0.5 * (np.asarray(x, dtype=float) - v) ** 2 / s2)

    def to_rules(self) -> list:
        """Takagi–Sugeno fuzzy rules of the clusters (see :class:`FuzzyRule`)."""
        rules = []
        for j in range(self.n_components):
            ante = [(v, float(self.means_[j, i]), float(np.sqrt(self.covariances_[j, i, i])))
                    for i, v in enumerate(self.continuous_)]
            disc = {v: dict(self.discrete_probs_[v].iloc[j]) for v in self.discrete_}
            rules.append(FuzzyRule(j, float(self.weights_[j]), ante, disc, float(self.scales_[j]),
                                   float(self.shapes_[j]), self._dist.name))
        return rules

    def cluster_kaplan_meier(self, time=None, event=None, memberships=None) -> list:
        """Membership-weighted Kaplan–Meier curves of the clusters (validation of the local models).

        Defaults to the training sample and its posterior memberships; for a
        validation sample pass ``time``, ``event`` and its memberships.
        """
        if time is None:
            t, d = self._train
            R = self.responsibilities_
        else:
            t, e, _ = check_surv(time, event)
            d = (e > 0).astype(int)
            R = memberships
        return [KaplanMeier().fit(t, d, weights=R[:, j]) for j in range(self.n_components)]

    def sample(self, n: int, random_state=None):
        """Draw ``(time, cluster, Xc)`` from the fitted mixture (continuous gates only)."""
        rng = as_rng(random_state)
        z = rng.choice(self.n_components, size=n, p=self.weights_)
        t = np.array([self._dist.ppf(rng.uniform(), self.scales_[j], self.shapes_[j]) for j in z])
        X = None
        if self.means_ is not None:
            X = np.vstack([rng.multivariate_normal(self.means_[j], self.covariances_[j]) for j in z])
        return t, z, X


def _gauss_logpdf(X, mean, cov):
    D = X - mean
    try:
        Lc = linalg.cholesky(cov, lower=True)
    except linalg.LinAlgError:
        Lc = linalg.cholesky(cov + np.eye(cov.shape[0]) * 1e-6 * np.trace(cov), lower=True)
    sol = linalg.solve_triangular(Lc, D.T, lower=True)
    return -0.5 * np.sum(sol**2, axis=0) - np.sum(np.log(np.diag(Lc))) - 0.5 * X.shape[1] * np.log(2 * np.pi)


def select_n_components(time, event=None, Xc=None, Xd=None, n_components: Sequence[int] = range(1, 7),
                        criterion: str = "aic", **kwargs):
    """Fit mixtures with several numbers of clusters and compare AIC and BIC.

    Returns ``(table, best_model)``; ``criterion`` (``"aic"`` or ``"bic"``) picks the model.
    """
    rows, models = [], {}
    for M in n_components:
        m = ClusterWeightedSurvival(n_components=M, **kwargs).fit(time, event, Xc, Xd)
        models[M] = m
        rows.append({"n_components": M, "loglik": m.loglik_, "n_parameters": m.n_parameters_,
                     "aic": m.aic_, "bic": m.bic_, "converged": m.converged_})
    tab = pd.DataFrame(rows).set_index("n_components")
    best = int(tab[criterion].idxmin())
    return tab, models[best]
