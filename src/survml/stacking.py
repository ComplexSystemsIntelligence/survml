r"""Survival stacking: any binary classifier becomes a survival model.

Survival stacking (Craig, Zhong and Tibshirani, 2025, Int. J. Biostat. 21:
37–51, preprint arXiv:2107.13480) casts a censored time-to-event problem as
a classification problem. For every period (risk-set time) the subjects still
at risk form a block of rows with their covariates and an encoding of the
time; the response is 1 for the subjects who fail in the period and 0 for the
others. The blocks are stacked and a classifier learns the discrete hazard

.. math:: h(t_k\mid\mathbf x)=P(T\in(t_{k-1},t_k]\mid T>t_{k-1},\mathbf x),\qquad
          \hat S(t_k\mid\mathbf x)=\prod_{l\le k}\bigl[1-\hat h(t_l\mid\mathbf x)\bigr].

With a one-hot time encoding and logistic regression the method is
approximately the Cox model (the time coefficients play the role of the
baseline hazard); with gradient boosting or random forests it gives non-linear
survival models with the classifier's own interpretation tools. Periods are
the distinct event times, or ``n_bins`` quantile intervals of the event times
for large samples (the discrete-time hazard model of Tutz and Schmid, 2016).
"""

from __future__ import annotations

import numpy as np

from ._utils import as_frame, check_surv, step_eval

__all__ = ["SurvivalStacking", "stack"]


def _cuts(t, d, n_bins):
    ev = np.unique(t[d > 0])
    if n_bins is None or ev.size <= n_bins:
        return ev
    q = np.unique(np.quantile(t[d > 0], np.linspace(0, 1, n_bins + 1)[1:]))
    return q


def stack(X, time, event, cuts, time_encoding: str = "onehot"):
    """Build the stacked (person-period) data set.

    Returns ``(Xs, ys, period, subject)``: the stacked design (covariates and
    time encoding), the binary responses, the period index and the subject index
    of every row. Subject :math:`i` is in the risk set of period :math:`k` if
    :math:`t_i>c_{k-1}`; it fails in period :math:`k` if it has an event with
    :math:`c_{k-1}<t_i\\le c_k`.
    """
    t, e, _ = check_surv(time, event)
    Z = as_frame(X, "x").to_numpy(dtype=float)
    lo = np.concatenate([[-np.inf], cuts[:-1]])
    K = cuts.size
    period = np.searchsorted(cuts, t, side="left")  # index of the period that contains t (K if after last cut)
    rows_i, rows_k, ys = [], [], []
    for i in range(t.size):
        last = min(period[i], K - 1)
        ks = np.arange(0, last + 1)
        ks = ks[t[i] > lo[ks]]
        rows_i.append(np.full(ks.size, i))
        rows_k.append(ks)
        y = np.zeros(ks.size)
        if e[i] > 0 and period[i] < K:
            y[ks == period[i]] = 1
        ys.append(y)
    ri, rk, y = np.concatenate(rows_i), np.concatenate(rows_k), np.concatenate(ys)
    return np.column_stack([Z[ri], _encode(rk, cuts, time_encoding)]), y, rk, ri


def _encode(k, cuts, how):
    K = cuts.size
    if how == "onehot":
        return np.eye(K)[k]
    mid = cuts[k]
    if how == "continuous":
        return np.column_stack([mid, np.log1p(mid)])
    if how == "spline":
        knots = np.quantile(cuts, [0.25, 0.5, 0.75])
        cols = [mid] + [np.clip(mid - kn, 0, None) ** 3 for kn in knots]
        return np.column_stack(cols)
    raise ValueError("time_encoding must be 'onehot', 'continuous' or 'spline'")


class SurvivalStacking:
    """Discrete-time survival model learned by any probabilistic classifier.

    Parameters
    ----------
    estimator : classifier, optional
        Any object with ``fit(X, y)`` and ``predict_proba(X)`` (scikit-learn
        API). Default: unpenalized-ish logistic regression (``C=1e4``), which
        approximates the Cox model.
    n_bins : int or None
        ``None`` = one period per distinct event time; otherwise quantile
        intervals of the event times.
    time_encoding : {"onehot", "continuous", "spline"}

    Attributes
    ----------
    cuts_ : ndarray
        Right ends of the periods.
    estimator_ : fitted classifier
    """

    def __init__(self, estimator=None, n_bins: int | None = 50, time_encoding: str = "onehot"):
        self.estimator = estimator
        self.n_bins = n_bins
        self.time_encoding = time_encoding

    def fit(self, X, time, event):
        t, e, _ = check_surv(time, event)
        self.feature_names_ = [str(c) for c in as_frame(X, "x").columns]
        self.cuts_ = _cuts(t, e, self.n_bins)
        Xs, ys, _, _ = stack(X, t, e, self.cuts_, self.time_encoding)
        if self.estimator is None:
            from sklearn.linear_model import LogisticRegression

            est = LogisticRegression(C=1e4, max_iter=5000)
        else:
            from sklearn.base import clone

            est = clone(self.estimator)
        self._scale = np.r_[np.std(Xs[:, : len(self.feature_names_)], axis=0) + 1e-12]
        self._mean = np.mean(Xs[:, : len(self.feature_names_)], axis=0)
        est.fit(self._standardize(Xs), ys)
        self.estimator_ = est
        self.n_rows_ = int(ys.size)
        return self

    def _standardize(self, Xs):
        Xs = Xs.copy()
        p = len(self.feature_names_)
        Xs[:, :p] = (Xs[:, :p] - self._mean) / self._scale
        return Xs

    def predict_hazard(self, X) -> np.ndarray:
        """Discrete hazards :math:`\\hat h(t_k\\mid\\mathbf x)`, shape (n, K)."""
        Z = as_frame(X, "x").to_numpy(dtype=float)
        n, K = Z.shape[0], self.cuts_.size
        k = np.tile(np.arange(K), n)
        Xs = np.column_stack([np.repeat(Z, K, axis=0), _encode(k, self.cuts_, self.time_encoding)])
        p = self.estimator_.predict_proba(self._standardize(Xs))[:, 1]
        return p.reshape(n, K)

    def predict_survival_function(self, X, times=None) -> np.ndarray:
        """:math:`\\hat S(t\\mid\\mathbf x)` at ``times`` (default: the period ends), shape (n, len(times))."""
        S = np.cumprod(1 - self.predict_hazard(X), axis=1)
        if times is None:
            return S
        tt = np.atleast_1d(np.asarray(times, dtype=float))
        return np.vstack([step_eval(self.cuts_, s, tt, left=1.0) for s in S])

    def predict_risk(self, X, horizon: float | None = None) -> np.ndarray:
        """Risk score: :math:`1-\\hat S(\\tau)` at ``horizon`` (default: the last period end)."""
        tau = self.cuts_[-1] if horizon is None else horizon
        return 1 - self.predict_survival_function(X, [tau])[:, 0]
