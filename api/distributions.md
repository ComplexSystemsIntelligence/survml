> Parametric lifetime distributions fitted to weighted, right-censored samples. The local models of the cluster-weighted mixture (survml.mixture) and of the cure model (survml.cure) are interchangeable members of this module.

Source: https://complexsystemsintelligence.github.io/survml/api/distributions.html

# Lifetime distributions

Parametric lifetime distributions fitted to weighted, right-censored samples.

The local models of the cluster-weighted mixture ([`survml.mixture`](https://complexsystemsintelligence.github.io/survml/api/mixture.html#module-survml.mixture)) and of the cure model ([`survml.cure`](https://complexsystemsintelligence.github.io/survml/api/cure.html#module-survml.cure)) are interchangeable members of this module. Every distribution maximizes the weighted censored log-likelihood

$$
\ell(\Theta)=\sum_n r_n\bigl[\delta_n\log f(t_n\mid\Theta)+(1-\delta_n)\log S(t_n\mid\Theta)\bigr],
$$

where $r_n$ are case weights (cluster memberships in the EM algorithm) and $\delta_n$ the event indicators. Without censoring the Weibull solution reduces to the closed-form EM updates (3.15)–(3.16) of Csalódi (2024).

Parametrizations (scale $\theta$, shape $\beta$):

- `weibull` — $S(t)=\exp[-(t/\theta)^\beta]$;

- `exponential` — $S(t)=\exp(-t/\theta)$;

- `lognormal` — $S(t)=1-\Phi[(\log t-\mu)/\sigma]$, reported as $\theta=e^\mu$, $\beta=1/\sigma$;

- `loglogistic` — $S(t)=1/[1+(t/\theta)^\beta]$.

Weibull, exponential, log-normal and log-logistic models for weighted censored data.

## Classes

| [`Lifetime`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.distributions.Lifetime.html#survml.distributions.Lifetime)() | Base class: a two-parameter (scale, shape) lifetime distribution. |
|---|---|

## Functions

| [`get_distribution`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.distributions.get_distribution.html#survml.distributions.get_distribution)(name) | A distribution object from its name (or the object itself). |
|---|---|

## Constants

| [`DISTRIBUTIONS`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.distributions.DISTRIBUTIONS.html#survml.distributions.DISTRIBUTIONS) |  |
|---|---|
