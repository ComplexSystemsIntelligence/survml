> Fine–Gray proportional subdistribution hazards regression. Cause of interest (event code). Ridge penalty tfrac12,penalizer,|β|^2 (stabilizes separated data; 0 = maximum likelihood).

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.competing.FineGray.html

# survml.competing.FineGray

classsurvml.competing.FineGray(*cause=1*, *penalizer=0.0*, *max_iter=50*, *tol=1e-09*, *conf_level=0.95*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/competing.html#FineGray)

Bases: [`object`](https://docs.python.org/3/builtins/functions.html#object)

Fine–Gray proportional subdistribution hazards regression.

Parameters:

**cause**[`int`](https://docs.python.org/3/builtins/functions.html#int)

Cause of interest (event code).

**penalizer**[`float`](https://docs.python.org/3/builtins/functions.html#float)

Ridge penalty $\tfrac12\,\mathrm{penalizer}\,\|\beta\|^2$ (stabilizes separated data; 0 = maximum likelihood).

**max_iter, tol**[`int`](https://docs.python.org/3/builtins/functions.html#int), [`float`](https://docs.python.org/3/builtins/functions.html#float)

Newton–Raphson stopping rule.

**conf_level**[`float`](https://docs.python.org/3/builtins/functions.html#float)

Attributes:

**coef_**[`ndarray`](https://numpy.org/doc/stable/reference/generated/numpy.ndarray.html#numpy.ndarray)

**se_, robust_se_**[`ndarray`](https://numpy.org/doc/stable/reference/generated/numpy.ndarray.html#numpy.ndarray)

Model-based and sandwich standard errors.

**summary_**`DataFrame`

Coefficients, subdistribution hazard ratios, robust SE, z, p and CI.

**baseline_**`DataFrame`

Event times and $\hat\Lambda_{c,0}$.

fit(*X*, *time*, *event*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/competing.html#FineGray.fit)

Fit the model. `X`: covariates (array or DataFrame); `event`: 0 censored, 1.. causes.

predict_cif(*X*, *times*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/competing.html#FineGray.predict_cif)

$\hat F_c(t\mid\mathbf x)$, shape (n, len(times)).

predict_risk(*X*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/competing.html#FineGray.predict_risk)

Linear predictor (higher = larger cumulative incidence).
