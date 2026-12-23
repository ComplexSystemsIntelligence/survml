> Distribution regression of a fully observed censoring time: hat P(C≥ cmidmathbf x). A probabilistic classifier is fitted to mathbb 1{C≥ c_k} for n_grid quantiles c_k of C;

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.conformal.CensoringModel.html

# survml.conformal.CensoringModel

classsurvml.conformal.CensoringModel(*estimator=None*, *n_grid=15*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/conformal.html#CensoringModel)

Bases: [`object`](https://docs.python.org/3/builtins/functions.html#object)

Distribution regression of a fully observed censoring time: $\hat P(C\ge c\mid\mathbf x)$.

A probabilistic classifier is fitted to $\mathbb 1\{C\ge c_k\}$ for `n_grid` quantiles $c_k$ of $C$; the curve is made monotone and interpolated linearly between the thresholds.

quantile(*X*, *q*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/conformal.html#CensoringModel.quantile)

Conditional `q`-quantile of $C$: smallest grid value with $P(C<c)\ge q$.

survival(*X*, *c*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/conformal.html#CensoringModel.survival)

$\hat P(C\ge c_i\mid\mathbf x_i)$; `c` is a scalar or one value per row.
