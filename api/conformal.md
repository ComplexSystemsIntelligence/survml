> Conformalized survival analysis: lower prediction bounds with a coverage guarantee. A survival model gives a curve;

Source: https://complexsystemsintelligence.github.io/survml/api/conformal.html

# Conformal bounds

Conformalized survival analysis: lower prediction bounds with a coverage guarantee.

A survival model gives a curve; a decision often needs one number with a guarantee: a time $\hat L(\mathbf x)$ that the subject will survive with probability at least $1-\alpha$. Under Type I censoring (the censoring time $C$ of every subject is known, e.g. the end of a study, a course or a contract), conformal inference provides such lower prediction bounds (LPBs) for any survival model.

- **Fixed cut-off** (Candès, Lei and Ren, 2023, JRSSB 85: 24–45). Calibration subjects with $C_i\ge c_0$ have an observed $T_i\wedge c_0$. With the conformity score $V_i=\alpha-\hat F(T_i\wedge c_0\mid\mathbf X_i)$ (CDR) and weights $w(\mathbf x)=1/\hat P(C\ge c_0\mid\mathbf x)$, the threshold $\eta(\mathbf x)$ is the $(1-\alpha)$ quantile of the weighted scores (with a point mass at $+\infty$ for the test point), and

$$
\hat L(\mathbf x)=\hat F^{-1}\bigl(\alpha-\eta(\mathbf x)\mid\mathbf x\bigr)\wedge c_0 .
$$

The bound is doubly robust: approximately valid if either the censoring model or the survival model is accurate, and exactly valid in finite samples when censoring is independent of $(T,\mathbf X)$.

- **Adaptive cut-offs** (Gui, Hore, Ren and Barber, 2024, Biometrika 111: 459–477). The family $\hat f_a(\mathbf x)=\min\{\hat q_a(\mathbf x),\hat q^C_{1-\beta}(\mathbf x)\}$ of candidate bounds (model quantiles capped by a high quantile of the censoring time, $\beta=1/\log|\mathcal I_2|$) is calibrated by the weighted miscoverage estimate

$$
\hat\alpha(a)=\frac{\sum_i\hat w_a(\mathbf X_i)\,\mathbb 1\{T_i<\hat f_a(\mathbf X_i)\le C_i\}}
{\sum_i\hat w_a(\mathbf X_i)\,\mathbb 1\{\hat f_a(\mathbf X_i)\le C_i\}},
$$

$\hat a=\sup\{a:\sup_{a'\le a}\hat\alpha(a')\le\alpha\}$ and $\hat L(\mathbf x)=\hat f_{\hat a}(\mathbf x)$. It avoids the loss of information of a single cut-off and is usually much less conservative.

Survival models enter through a small protocol: `fit(X,time,event)` and `predict_survival_function(X,times)` (e.g. [`SurvivalStacking`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.stacking.SurvivalStacking.html#survml.stacking.SurvivalStacking), the default). The conditional censoring distribution is estimated by distribution regression (a classifier per threshold of $C$).

Lower prediction bounds with fixed and adaptive cut-offs.

## Classes

| [`CensoringModel`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.conformal.CensoringModel.html#survml.conformal.CensoringModel)([estimator, n_grid]) | Distribution regression of a fully observed censoring time: $\hat P(C\ge c\mid\mathbf x)$. |
|---|---|
| [`ConformalSurvival`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.conformal.ConformalSurvival.html#survml.conformal.ConformalSurvival)([model, alpha, method, ...]) | Conformal lower prediction bounds for survival times under Type I censoring. |
