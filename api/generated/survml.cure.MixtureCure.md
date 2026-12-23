> Logistic–Weibull mixture cure model fitted by EM. EM stopping rule (relative change of the marginal log-likelihood). boldsymbolγ (intercept first). logθ, logβ and boldsymboleta.

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.cure.MixtureCure.html

# survml.cure.MixtureCure

classsurvml.cure.MixtureCure(*max_iter=500*, *tol=1e-09*, *conf_level=0.95*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/cure.html#MixtureCure)

Bases: [`object`](https://docs.python.org/3/builtins/functions.html#object)

Logistic–Weibull mixture cure model fitted by EM.

Parameters:

**max_iter, tol**[`int`](https://docs.python.org/3/builtins/functions.html#int), [`float`](https://docs.python.org/3/builtins/functions.html#float)

EM stopping rule (relative change of the marginal log-likelihood).

**conf_level**[`float`](https://docs.python.org/3/builtins/functions.html#float)

Attributes:

**incidence_**`Series`

$\boldsymbol\gamma$ (`intercept` first).

**latency_**`Series`

$\log\theta$, $\log\beta$ and $\boldsymbol\eta$.

**summary_**`DataFrame`

Estimates, standard errors, z and p-values of both parts.

**cure_fraction_**[`float`](https://docs.python.org/3/builtins/functions.html#float)

Mean of $1-\pi(\mathbf z_i)$ over the sample.

cure_probability(*Z=None*, *n=None*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/cure.html#MixtureCure.cure_probability)

$1-\pi(\mathbf z)$ for every row of `Z`.

fit(*time*, *event*, *Z=None*, *X=None*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/cure.html#MixtureCure.fit)

Fit with incidence covariates `Z` and latency covariates `X` (either may be `None`).

latency_survival(*times*, *X=None*, *n=None*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/cure.html#MixtureCure.latency_survival)

$S_u(t\mid\mathbf x)$ of the susceptible subjects, shape (n, len(times)).

posterior_susceptible()[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/cure.html#MixtureCure.posterior_susceptible)

E-step weights $w_i$ of the training subjects.

survival_function(*times*, *Z=None*, *X=None*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/cure.html#MixtureCure.survival_function)

Population survival $1-\pi+\pi S_u(t)$, shape (n, len(times)).
