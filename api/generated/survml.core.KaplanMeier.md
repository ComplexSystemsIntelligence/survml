> Kaplan–Meier product-limit estimator with weights and delayed entry. Level of the pointwise confidence intervals (log–log transformation of the Greenwood variance).

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.core.KaplanMeier.html

# survml.core.KaplanMeier

classsurvml.core.KaplanMeier(*conf_level=0.95*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/core.html#KaplanMeier)

Bases: `_StepCurve`

Kaplan–Meier product-limit estimator with weights and delayed entry.

Parameters:

**conf_level**[`float`](https://docs.python.org/3/builtins/functions.html#float)

Level of the pointwise confidence intervals (log–log transformation of the Greenwood variance).

Attributes:

**timeline_**[`ndarray`](https://numpy.org/doc/stable/reference/generated/numpy.ndarray.html#numpy.ndarray)

Distinct observed times $t_f$.

**survival_**[`ndarray`](https://numpy.org/doc/stable/reference/generated/numpy.ndarray.html#numpy.ndarray)

$\hat S(t_f)$.

**at_risk_, events_**[`ndarray`](https://numpy.org/doc/stable/reference/generated/numpy.ndarray.html#numpy.ndarray)

$N_f$ and $m_f$ (sums of weights).

**variance_**[`ndarray`](https://numpy.org/doc/stable/reference/generated/numpy.ndarray.html#numpy.ndarray)

Greenwood variance of $\hat S(t_f)$.

**ci_lower_, ci_upper_**[`ndarray`](https://numpy.org/doc/stable/reference/generated/numpy.ndarray.html#numpy.ndarray)

Pointwise confidence limits.

cdf(*t*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/core.html#KaplanMeier.cdf)

$1-\hat S(t)$.

fit(*time*, *event=None*, *weights=None*, *entry=None*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/core.html#KaplanMeier.fit)

Fit to times, event indicators (any positive code is an event), weights.

predict(*t*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/core.html#KaplanMeier.predict)

$\hat S(t)$ at the times `t`.

quantile(*p=0.5*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/core.html#KaplanMeier.quantile)

Smallest time with $\hat S(t)\le 1-p$ (`inf` if never reached).

rmst(*tau*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/core.html#KaplanMeier.rmst)

Restricted mean survival time $\int_0^\tau \hat S(u)\,du$.

survival_function(*t*)

$\hat S(t)$ at the times `t`.
