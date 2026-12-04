r"""Conformalized survival analysis: lower prediction bounds with a coverage guarantee.

A survival model gives a curve; a decision often needs one number with a
guarantee: a time :math:`\hat L(\mathbf x)` that the subject will survive with
probability at least :math:`1-\alpha`. Under Type I censoring (the censoring
time :math:`C` of every subject is known, e.g. the end of a study, a course or
a contract), conformal inference provides such lower prediction bounds (LPBs)
for any survival model.

* **Fixed cut-off** (Candès, Lei and Ren, 2023, JRSSB 85: 24–45). Calibration
  subjects with :math:`C_i\ge c_0` have an observed :math:`T_i\wedge c_0`. With the
  conformity score :math:`V_i=\alpha-\hat F(T_i\wedge c_0\mid\mathbf X_i)` (CDR) and
  weights :math:`w(\mathbf x)=1/\hat P(C\ge c_0\mid\mathbf x)`, the threshold
  :math:`\eta(\mathbf x)` is the :math:`(1-\alpha)` quantile of the weighted scores
  (with a point mass at :math:`+\infty` for the test point), and

  .. math:: \hat L(\mathbf x)=\hat F^{-1}\bigl(\alpha-\eta(\mathbf x)\mid\mathbf x\bigr)\wedge c_0 .

  The bound is doubly robust: approximately valid if either the censoring
  model or the survival model is accurate, and exactly valid in finite samples
  when censoring is independent of :math:`(T,\mathbf X)`.
* **Adaptive cut-offs** (Gui, Hore, Ren and Barber, 2024, Biometrika 111:
  459–477). The family :math:`\hat f_a(\mathbf x)=\min\{\hat q_a(\mathbf x),\hat q^C_{1-\beta}(\mathbf x)\}`
  of candidate bounds (model quantiles capped by a high quantile of the
  censoring time, :math:`\beta=1/\log|\mathcal I_2|`) is calibrated by the weighted
  miscoverage estimate

  .. math:: \hat\alpha(a)=\frac{\sum_i\hat w_a(\mathbf X_i)\,\mathbb 1\{T_i<\hat f_a(\mathbf X_i)\le C_i\}}
                               {\sum_i\hat w_a(\mathbf X_i)\,\mathbb 1\{\hat f_a(\mathbf X_i)\le C_i\}},

  :math:`\hat a=\sup\{a:\sup_{a'\le a}\hat\alpha(a')\le\alpha\}` and
  :math:`\hat L(\mathbf x)=\hat f_{\hat a}(\mathbf x)`. It avoids the loss of information of
  a single cut-off and is usually much less conservative.

Survival models enter through a small protocol: ``fit(X, time, event)`` and
``predict_survival_function(X, times)`` (e.g. :class:`~survml.stacking.SurvivalStacking`,
the default). The conditional censoring distribution is estimated by
distribution regression (a classifier per threshold of :math:`C`).
"""

from __future__ import annotations

import numpy as np

from ._utils import as_frame, as_rng, check_surv

__all__ = ["CensoringModel", "ConformalSurvival"]


class CensoringModel:
    r"""Distribution regression of a fully observed censoring time: :math:`\hat P(C\ge c\mid\mathbf x)`.

    A probabilistic classifier is fitted to :math:`\mathbb 1\{C\ge c_k\}` for ``n_grid``
    quantiles :math:`c_k` of :math:`C`; the curve is made monotone and interpolated
    linearly between the thresholds.
    """

    def __init__(self, estimator=None, n_grid: int = 15):
        self.estimator = estimator
        self.n_grid = n_grid

    def fit(self, X, C):
        from sklearn.base import clone
        from sklearn.linear_model import LogisticRegression

        Z = as_frame(X, "x").to_numpy(dtype=float)
        C = np.asarray(C, dtype=float)
        self.grid_ = np.unique(np.quantile(C, np.linspace(0, 1, self.n_grid + 2)[1:-1]))
        self.models_ = []
        for c in self.grid_:
            y = (C >= c).astype(int)
            if y.min() == y.max():
                self.models_.append(float(y[0]))
                continue
            est = LogisticRegression(max_iter=2000) if self.estimator is None else clone(self.estimator)
            self.models_.append(est.fit(Z, y))
        self.cmin_, self.cmax_ = float(C.min()), float(C.max())
        return self

    def survival(self, X, c) -> np.ndarray:
        r""":math:`\hat P(C\ge c_i\mid\mathbf x_i)`; ``c`` is a scalar or one value per row."""
        Z = as_frame(X, "x").to_numpy(dtype=float)
        n = Z.shape[0]
        P = np.column_stack([np.full(n, m) if isinstance(m, float) else m.predict_proba(Z)[:, 1]
                             for m in self.models_])
        P = np.minimum.accumulate(P, axis=1)
        g = np.concatenate([[self.cmin_], self.grid_, [self.cmax_ + 1e-9]])
        P = np.column_stack([np.ones(n), P, np.zeros(n)])
        c = np.broadcast_to(np.asarray(c, dtype=float), (n,))
        return np.array([np.interp(ci, g, pi) for ci, pi in zip(c, P)])

    def quantile(self, X, q: float) -> np.ndarray:
        """Conditional ``q``-quantile of :math:`C`: smallest grid value with :math:`P(C<c)\\ge q`."""
        Z = as_frame(X, "x")
        fine = np.linspace(self.cmin_, self.cmax_, 200)
        S = np.column_stack([self.survival(Z, np.full(len(Z), c)) for c in fine])
        idx = np.argmax(1 - S >= q, axis=1)
        return np.where((1 - S >= q).any(axis=1), fine[idx], self.cmax_)


def _inverse_cdf(S, grid, p):
    """Row-wise :math:`\\inf\\{t: \\hat F(t)\\ge p\\}` of the piecewise-linear :math:`\\hat F=1-S` on ``grid``.

    The inverse is exact for the linear interpolation that also evaluates the
    conformity scores; ``inf`` if :math:`\\hat F` never reaches ``p``, 0 if ``p <= 0``.
    """
    F = np.maximum.accumulate(1 - S, axis=1)
    p = np.broadcast_to(np.asarray(p, dtype=float), (S.shape[0],))
    hit = F >= p[:, None] - 1e-12
    k = np.argmax(hit, axis=1)
    rows = np.arange(S.shape[0])
    km1 = np.clip(k - 1, 0, None)
    f0, f1 = F[rows, km1], F[rows, k]
    g0, g1 = grid[km1], grid[k]
    with np.errstate(divide="ignore", invalid="ignore"):
        frac = np.where(f1 > f0, (p - f0) / (f1 - f0), 1.0)
    t = np.where(k > 0, g0 + np.clip(frac, 0, 1) * (g1 - g0), grid[0])
    out = np.where(hit.any(axis=1), t, np.inf)
    return np.where(p <= 0, 0.0, out)


def _weighted_quantile_inf(values, weights, w_test, level):
    """(level)-quantile of sum_i p_i δ_{V_i} + p_inf δ_{+inf}, Quantile = sup{z : Q(Z<=z) < level}."""
    o = np.argsort(values)
    v, w = values[o], weights[o]
    tot = w.sum() + w_test
    cum = np.cumsum(w) / tot
    k = np.searchsorted(cum, level, side="left")
    return v[k] if k < v.size else np.inf


class ConformalSurvival:
    r"""Conformal lower prediction bounds for survival times under Type I censoring.

    Parameters
    ----------
    model : estimator, optional
        Survival model with ``fit(X, time, event)`` and
        ``predict_survival_function(X, times)``; default
        :class:`~survml.stacking.SurvivalStacking` with logistic regression.
    alpha : float
        Miscoverage level; the bounds aim at :math:`P(T\ge\hat L(\mathbf X))\ge1-\alpha`.
    method : {"adaptive", "fixed"}
        Adaptive cut-offs (Gui et al., 2024) or a fixed cut-off (Candès et al., 2023).
    c0 : float or "auto"
        Cut-off of the fixed method; ``"auto"`` chooses among quantiles of
        :math:`C` the one with the largest mean bound on a hold-out part of the
        training fold.
    censoring_model : CensoringModel, optional
    calib_frac : float
        Share of the data used for calibration.
    n_grid : int
        Time grid of the survival curves.
    weight_cap : float, optional
        Upper bound of the weights (default :math:`\log|\mathcal I_2|` for the adaptive
        method, 1000 for the fixed method).
    random_state : int, optional
    """

    def __init__(self, model=None, alpha: float = 0.1, method: str = "adaptive", c0="auto",
                 censoring_model: CensoringModel | None = None, calib_frac: float = 0.5, n_grid: int = 300,
                 weight_cap: float | None = None, random_state=None):
        self.model = model
        self.alpha = alpha
        self.method = method
        self.c0 = c0
        self.censoring_model = censoring_model
        self.calib_frac = calib_frac
        self.n_grid = n_grid
        self.weight_cap = weight_cap
        self.random_state = random_state

    def _new_model(self):
        if self.model is None:
            from .stacking import SurvivalStacking

            return SurvivalStacking(n_bins=40)
        from sklearn.base import clone

        try:
            return clone(self.model)
        except Exception:  # noqa: BLE001 - not a scikit-learn estimator
            import copy

            return copy.deepcopy(self.model)

    def fit(self, X, time, event, censor_time):
        """Split, fit the survival and censoring models, and calibrate.

        ``censor_time`` is :math:`C_i` for every subject (Type I censoring); for
        subjects with an event it is the time at which they *would* have been censored.
        """
        Xf = as_frame(X, "x").reset_index(drop=True)
        t, e, _ = check_surv(time, event)
        C = np.asarray(censor_time, dtype=float)
        rng = as_rng(self.random_state)
        n = t.size
        perm = rng.permutation(n)
        n2 = int(round(self.calib_frac * n))
        cal, tr = perm[:n2], perm[n2:]
        self.grid_ = np.linspace(0, np.quantile(C, 0.995), self.n_grid)
        self.model_ = self._new_model().fit(Xf.iloc[tr], t[tr], e[tr])
        self.censoring_model_ = (self.censoring_model or CensoringModel()).fit(Xf.iloc[tr], C[tr])
        self._cal = (Xf.iloc[cal].reset_index(drop=True), t[cal], e[cal], C[cal])
        if self.method == "fixed":
            self.c0_ = self._choose_c0(Xf.iloc[tr].reset_index(drop=True), t[tr], e[tr], C[tr], rng) \
                if self.c0 == "auto" else float(self.c0)
            self._prepare_fixed()
        elif self.method == "adaptive":
            self._calibrate_adaptive()
        else:
            raise ValueError("method must be 'adaptive' or 'fixed'")
        return self

    # ----------------------------------------------------------- fixed cut-off
    def _fixed_scores(self, Xc, tc, Cc, c0, model, cens):
        keep = Cc >= c0
        Xk = Xc[keep]
        S = model.predict_survival_function(Xk, self.grid_)
        y = np.minimum(tc[keep], c0)
        F_at = np.array([1 - np.interp(yi, self.grid_, si) for yi, si in zip(y, S)])
        V = self.alpha - F_at
        W = 1.0 / np.maximum(cens.survival(Xk, np.full(len(Xk), c0)), 1e-12)
        cap = 1000.0 if self.weight_cap is None else self.weight_cap
        return V, np.minimum(W, cap)

    def _prepare_fixed(self):
        Xc, tc, _, Cc = self._cal
        self._V, self._W = self._fixed_scores(Xc, tc, Cc, self.c0_, self.model_, self.censoring_model_)

    def _lpb_fixed(self, X, V, W, c0, model, cens):
        Xf = as_frame(X, "x")
        S = model.predict_survival_function(Xf, self.grid_)
        cap = 1000.0 if self.weight_cap is None else self.weight_cap
        wt = np.minimum(1.0 / np.maximum(cens.survival(Xf, np.full(len(Xf), c0)), 1e-12), cap)
        eta = np.array([_weighted_quantile_inf(V, W, w, 1 - self.alpha) for w in wt])
        L = _inverse_cdf(S, self.grid_, self.alpha - eta)
        return np.minimum(L, c0)

    def _choose_c0(self, X, t, e, C, rng):
        cands = np.unique(np.quantile(C, [0.1, 0.25, 0.4, 0.55, 0.7, 0.85]))
        n = t.size
        perm = rng.permutation(n)
        h = int(0.25 * n)
        ho, fi = perm[:h], perm[h:]
        m = self._new_model().fit(X.iloc[fi], t[fi], e[fi])
        cm = (self.censoring_model or CensoringModel()).fit(X.iloc[fi], C[fi])
        best, best_c = -np.inf, cands[0]
        half = fi[: len(fi) // 2]
        for c0 in cands:
            V, W = self._fixed_scores(X.iloc[half].reset_index(drop=True), t[half], C[half], c0, m, cm)
            if V.size < 10:
                continue
            L = self._lpb_fixed(X.iloc[ho], V, W, c0, m, cm)
            score = np.mean(np.where(np.isfinite(L), L, 0))
            if score > best:
                best, best_c = score, c0
        return float(best_c)

    # ------------------------------------------------------- adaptive cut-offs
    def _family(self, S, qC, a):
        """:math:`\\hat f_a(\\mathbf x)=\\min\\{\\hat q_a(\\mathbf x),\\hat q^C_{1-\\beta}(\\mathbf x)\\}` for a vector of a."""
        q = _inverse_cdf(S, self.grid_, a)
        return np.minimum(q, qC)

    def _calibrate_adaptive(self):
        Xc, tc, ec, Cc = self._cal
        n2 = tc.size
        beta = 1.0 / np.log(max(n2, 3))
        self.beta_ = beta
        cap = np.log(n2) if self.weight_cap is None else self.weight_cap
        S = self.model_.predict_survival_function(Xc, self.grid_)
        qC = self.censoring_model_.quantile(Xc, 1 - beta)
        self.a_grid_ = np.linspace(0.0, 0.99, 199)
        alphas = []
        for a in self.a_grid_:
            f = self._family(S, qC, np.full(n2, a))
            w = np.minimum(1.0 / np.maximum(self.censoring_model_.survival(Xc, f), 1e-12), cap)
            obs = f <= Cc
            miss = obs & (tc < f)
            den = np.sum(w * obs)
            alphas.append(np.sum(w * miss) / den if den > 0 else 0.0)
        self.alpha_hat_ = np.array(alphas)
        run = np.maximum.accumulate(self.alpha_hat_)
        ok = np.nonzero(run <= self.alpha)[0]
        self.a_hat_ = float(self.a_grid_[ok[-1]]) if ok.size else 0.0

    # ----------------------------------------------------------------- predict
    def predict(self, X) -> np.ndarray:
        """Lower prediction bounds :math:`\\hat L(\\mathbf x)`."""
        Xf = as_frame(X, "x")
        if self.method == "fixed":
            return self._lpb_fixed(Xf, self._V, self._W, self.c0_, self.model_, self.censoring_model_)
        S = self.model_.predict_survival_function(Xf, self.grid_)
        qC = self.censoring_model_.quantile(Xf, 1 - self.beta_)
        return self._family(S, qC, np.full(len(Xf), self.a_hat_))

    @staticmethod
    def coverage(lpb, true_time) -> float:
        """Empirical coverage :math:`\\frac1n\\sum_i\\mathbb 1\\{T_i\\ge\\hat L_i\\}` (needs the true times)."""
        return float(np.mean(np.asarray(true_time) >= np.asarray(lpb)))
