> Discrete-time survival model learned by any probabilistic classifier. Any object with fit(X, y) and predict_proba(X) (scikit-learn API). Default: unpenalized-ish logistic regression (C=1e4), which approximates the Cox model.

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.stacking.SurvivalStacking.html

# survml.stacking.SurvivalStacking

classsurvml.stacking.SurvivalStacking(*estimator=None*, *n_bins=50*, *time_encoding='onehot'*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/stacking.html#SurvivalStacking)

Bases: [`object`](https://docs.python.org/3/builtins/functions.html#object)

Discrete-time survival model learned by any probabilistic classifier.

Parameters:

**estimator**`classifier`, `optional`

Any object with `fit(X,y)` and `predict_proba(X)` (scikit-learn API). Default: unpenalized-ish logistic regression (`C=1e4`), which approximates the Cox model.

**n_bins**[`int`](https://docs.python.org/3/builtins/functions.html#int) or [`None`](https://docs.python.org/3/builtins/constants.html#None)

`None` = one period per distinct event time; otherwise quantile intervals of the event times.

**time_encoding**{“onehot”, “continuous”, “spline”}

Attributes:

**cuts_**[`ndarray`](https://numpy.org/doc/stable/reference/generated/numpy.ndarray.html#numpy.ndarray)

Right ends of the periods.

**estimator_**`fitted``classifier`

predict_hazard(*X*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/stacking.html#SurvivalStacking.predict_hazard)

Discrete hazards $\hat h(t_k\mid\mathbf x)$, shape (n, K).

predict_risk(*X*, *horizon=None*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/stacking.html#SurvivalStacking.predict_risk)

Risk score: $1-\hat S(\tau)$ at `horizon` (default: the last period end).

predict_survival_function(*X*, *times=None*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/stacking.html#SurvivalStacking.predict_survival_function)

$\hat S(t\mid\mathbf x)$ at `times` (default: the period ends), shape (n, len(times)).
