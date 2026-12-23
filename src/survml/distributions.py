r"""Parametric lifetime distributions fitted to weighted, right-censored samples.

The local models of the cluster-weighted mixture (:mod:`survml.mixture`) and of
the cure model (:mod:`survml.cure`) are interchangeable members of this module.
Every distribution maximizes the weighted censored log-likelihood

.. math:: \ell(\Theta)=\sum_n r_n\bigl[\delta_n\log f(t_n\mid\Theta)+(1-\delta_n)\log S(t_n\mid\Theta)\bigr],

where :math:`r_n` are case weights (cluster memberships in the EM algorithm)
and :math:`\delta_n` the event indicators. Without censoring the Weibull
solution reduces to the closed-form EM updates (3.15)–(3.16) of Csalódi (2024).

Parametrizations (scale :math:`\theta`, shape :math:`\beta`):

* ``weibull`` — :math:`S(t)=\exp[-(t/\theta)^\beta]`;
* ``exponential`` — :math:`S(t)=\exp(-t/\theta)`;
* ``lognormal`` — :math:`S(t)=1-\Phi[(\log t-\mu)/\sigma]`, reported as
  :math:`\theta=e^\mu`, :math:`\beta=1/\sigma`;
* ``loglogistic`` — :math:`S(t)=1/[1+(t/\theta)^\beta]`.
"""

from __future__ import annotations

import numpy as np
from scipy import optimize, special, stats

__all__ = ["Lifetime", "get_distribution", "DISTRIBUTIONS"]

_EPS = 1e-300


class Lifetime:
    """Base class: a two-parameter (scale, shape) lifetime distribution."""

    name = "base"
    n_params = 2

    # --- to be implemented -------------------------------------------------
    def logpdf(self, t, scale, shape):  # pragma: no cover - abstract
        raise NotImplementedError

    def logsf(self, t, scale, shape):  # pragma: no cover - abstract
        raise NotImplementedError

    def ppf(self, p, scale, shape):  # pragma: no cover - abstract
        raise NotImplementedError

    # --- shared --------------------------------------------------------------
    def sf(self, t, scale, shape):
        return np.exp(self.logsf(t, scale, shape))

    def cdf(self, t, scale, shape):
        return -np.expm1(self.logsf(t, scale, shape))

    def pdf(self, t, scale, shape):
        return np.exp(self.logpdf(t, scale, shape))

    def hazard(self, t, scale, shape):
        return np.exp(self.logpdf(t, scale, shape) - self.logsf(t, scale, shape))

    def loglik_terms(self, t, d, scale, shape):
        """:math:`\\delta\\log f+(1-\\delta)\\log S` for every observation."""
        t = np.maximum(np.asarray(t, dtype=float), 1e-12)
        d = np.asarray(d, dtype=float)
        # np.where, not a weighted sum: 0 * (-inf) would be NaN
        return np.where(np.asarray(d) > 0, self.logpdf(t, scale, shape), self.logsf(t, scale, shape))

    def median(self, scale, shape):
        return float(self.ppf(0.5, scale, shape))

    def mean(self, scale, shape):  # numerical by default
        return float(optimize.quad(lambda u: self.sf(u, scale, shape), 0, np.inf, limit=200)[0])

    def fit(self, t, d=None, w=None, init=None):
        """Weighted censored maximum likelihood; returns ``(scale, shape)``."""
        t = np.maximum(np.asarray(t, dtype=float), 1e-12)
        d = np.ones_like(t) if d is None else np.asarray(d, dtype=float)
        w = np.ones_like(t) if w is None else np.asarray(w, dtype=float)
        s = np.exp(np.sum(w * np.log(t)) / max(w.sum(), _EPS))
        u = t / s
        x0 = np.array([0.0, 0.0]) if init is None else np.array([np.log(init[0] / s), np.log(init[1])])

        def nll(x):
            return -np.sum(w * self.loglik_terms(u, d, np.exp(x[0]), np.exp(x[1])))

        res = optimize.minimize(nll, x0, method="L-BFGS-B", bounds=[(-30, 30), (np.log(0.02), np.log(80))])
        return float(np.exp(res.x[0]) * s), float(np.exp(res.x[1]))


class Weibull(Lifetime):
    name = "weibull"

    def logpdf(self, t, scale, shape):
        z = np.maximum(t, 1e-300) / scale
        return np.log(shape / scale) + (shape - 1) * np.log(z) - z**shape

    def logsf(self, t, scale, shape):
        return -((np.asarray(t, dtype=float) / scale) ** shape)

    def ppf(self, p, scale, shape):
        return scale * (-np.log1p(-np.asarray(p, dtype=float))) ** (1 / shape)

    def mean(self, scale, shape):
        return float(scale * special.gamma(1 + 1 / shape))

    def fit(self, t, d=None, w=None, init=None):
        r"""Closed-form scale and a one-dimensional root for the shape.

        With :math:`R=\sum_n r_n\delta_n` the score equations are

        .. math::
           \theta^\beta=\frac{\sum_n r_n t_n^\beta}{R},\qquad
           \frac{R}{\beta}+\sum_n r_n\delta_n\log t_n-R\,\frac{\sum_n r_n t_n^\beta\log t_n}{\sum_n r_n t_n^\beta}=0 .
        """
        t = np.maximum(np.asarray(t, dtype=float), 1e-12)
        d = np.ones_like(t) if d is None else np.asarray(d, dtype=float)
        w = np.ones_like(t) if w is None else np.asarray(w, dtype=float)
        R = float(np.sum(w * d))
        if R <= 1e-10 or w.sum() <= 1e-10:
            if init is not None:  # no events: keep the previous parameters, the likelihood cannot fall
                return float(init[0]), float(init[1])
            return float(np.average(t, weights=w + 1e-12) * 2), 1.0
        s = np.exp(np.sum(w * d * np.log(t)) / R) if R > 0 else np.median(t)
        lu = np.log(t / s)

        def g(b):
            ub = np.exp(np.clip(b * lu, -700, 700))
            return R / b + np.sum(w * d * lu) - R * np.sum(w * ub * lu) / np.sum(w * ub)

        lo, hi = 0.02, 80.0
        if g(lo) * g(hi) > 0:
            b = lo if abs(g(lo)) < abs(g(hi)) else hi
        else:
            b = optimize.brentq(g, lo, hi, xtol=1e-10)
        theta = s * (np.sum(w * np.exp(np.clip(b * lu, -700, 700))) / R) ** (1 / b)
        return float(theta), float(b)


class Exponential(Lifetime):
    name = "exponential"
    n_params = 1

    def logpdf(self, t, scale, shape=1.0):
        return -np.log(scale) - np.asarray(t, dtype=float) / scale

    def logsf(self, t, scale, shape=1.0):
        return -np.asarray(t, dtype=float) / scale

    def ppf(self, p, scale, shape=1.0):
        return -scale * np.log1p(-np.asarray(p, dtype=float))

    def mean(self, scale, shape=1.0):
        return float(scale)

    def fit(self, t, d=None, w=None, init=None):
        t = np.asarray(t, dtype=float)
        d = np.ones_like(t) if d is None else np.asarray(d, dtype=float)
        w = np.ones_like(t) if w is None else np.asarray(w, dtype=float)
        R = max(float(np.sum(w * d)), 1e-10)
        return float(np.sum(w * t) / R), 1.0


class LogNormal(Lifetime):
    name = "lognormal"

    def logpdf(self, t, scale, shape):
        sig = 1.0 / shape
        lt = np.log(np.maximum(t, 1e-300))
        return stats.norm.logpdf((lt - np.log(scale)) / sig) - np.log(sig) - lt

    def logsf(self, t, scale, shape):
        sig = 1.0 / shape
        lt = np.log(np.maximum(np.asarray(t, dtype=float), 1e-300))
        return stats.norm.logsf((lt - np.log(scale)) / sig)

    def ppf(self, p, scale, shape):
        return scale * np.exp(stats.norm.ppf(p) / shape)

    def mean(self, scale, shape):
        return float(scale * np.exp(0.5 / shape**2))


class LogLogistic(Lifetime):
    name = "loglogistic"

    def logpdf(self, t, scale, shape):
        z = np.maximum(t, 1e-300) / scale
        # logaddexp(0, b log z) = log(1 + z^b) without the overflow of z^b
        return np.log(shape / scale) + (shape - 1) * np.log(z) - 2 * np.logaddexp(0.0, shape * np.log(z))

    def logsf(self, t, scale, shape):
        z = np.maximum(np.asarray(t, dtype=float), 1e-300) / scale
        return -np.logaddexp(0.0, shape * np.log(z))

    def ppf(self, p, scale, shape):
        p = np.asarray(p, dtype=float)
        return scale * (p / (1 - p)) ** (1 / shape)


DISTRIBUTIONS = {"weibull": Weibull, "exponential": Exponential, "lognormal": LogNormal,
                 "loglogistic": LogLogistic}


def get_distribution(name) -> Lifetime:
    """A distribution object from its name (or the object itself)."""
    if isinstance(name, Lifetime):
        return name
    try:
        return DISTRIBUTIONS[str(name).lower()]()
    except KeyError as exc:
        raise ValueError(f"unknown distribution {name!r}; choose from {sorted(DISTRIBUTIONS)}") from exc
