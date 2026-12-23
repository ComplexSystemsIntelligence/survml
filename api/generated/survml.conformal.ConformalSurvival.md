> Conformal lower prediction bounds for survival times under Type I censoring. Survival model with fit(X, time, event) and predict_survival_function(X, times); default SurvivalStacking with logistic regression.

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.conformal.ConformalSurvival.html

# survml.conformal.ConformalSurvival

classsurvml.conformal.ConformalSurvival(*model=None*, *alpha=0.1*, *method='adaptive'*, *c0='auto'*, *censoring_model=None*, *calib_frac=0.5*, *n_grid=300*, *weight_cap=None*, *random_state=None*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/conformal.html#ConformalSurvival)

Bases: [`object`](https://docs.python.org/3/builtins/functions.html#object)

Conformal lower prediction bounds for survival times under Type I censoring.

Parameters:

**model**`estimator`, `optional`

Survival model with `fit(X,time,event)` and `predict_survival_function(X,times)`; default [`SurvivalStacking`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.stacking.SurvivalStacking.html#survml.stacking.SurvivalStacking) with logistic regression.

**alpha**[`float`](https://docs.python.org/3/builtins/functions.html#float)

Miscoverage level; the bounds aim at $P(T\ge\hat L(\mathbf X))\ge1-\alpha$.

**method**{“adaptive”, “fixed”}

Adaptive cut-offs (Gui et al., 2024) or a fixed cut-off (Candès et al., 2023).

**c0**[`float`](https://docs.python.org/3/builtins/functions.html#float) or “auto”

Cut-off of the fixed method; `"auto"` chooses among quantiles of $C$ the one with the largest mean bound on a hold-out part of the training fold.

**censoring_model**[`CensoringModel`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.conformal.CensoringModel.html#survml.conformal.CensoringModel), `optional`

**calib_frac**[`float`](https://docs.python.org/3/builtins/functions.html#float)

Share of the data used for calibration.

**n_grid**[`int`](https://docs.python.org/3/builtins/functions.html#int)

Time grid of the survival curves.

**weight_cap**[`float`](https://docs.python.org/3/builtins/functions.html#float), `optional`

Upper bound of the weights (default $\log|\mathcal I_2|$ for the adaptive method, 1000 for the fixed method).

**random_state**[`int`](https://docs.python.org/3/builtins/functions.html#int), `optional`

staticcoverage(*lpb*, *true_time*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/conformal.html#ConformalSurvival.coverage)

Empirical coverage $\frac1n\sum_i\mathbb 1\{T_i\ge\hat L_i\}$ (needs the true times).

fit(*X*, *time*, *event*, *censor_time*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/conformal.html#ConformalSurvival.fit)

Split, fit the survival and censoring models, and calibrate.

`censor_time` is $C_i$ for every subject (Type I censoring); for subjects with an event it is the time at which they *would* have been censored.

predict(*X*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/conformal.html#ConformalSurvival.predict)

Lower prediction bounds $\hat L(\mathbf x)$.
