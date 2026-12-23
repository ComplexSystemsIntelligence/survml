> Base class: a two-parameter (scale, shape) lifetime distribution. Weighted censored maximum likelihood; returns (scale, shape). δlog f+(1-δ)log S for every observation.

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.distributions.Lifetime.html

# survml.distributions.Lifetime

classsurvml.distributions.Lifetime[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/distributions.html#Lifetime)

Bases: [`object`](https://docs.python.org/3/builtins/functions.html#object)

Base class: a two-parameter (scale, shape) lifetime distribution.

fit(*t*, *d=None*, *w=None*, *init=None*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/distributions.html#Lifetime.fit)

Weighted censored maximum likelihood; returns `(scale,shape)`.

loglik_terms(*t*, *d*, *scale*, *shape*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/distributions.html#Lifetime.loglik_terms)

$\delta\log f+(1-\delta)\log S$ for every observation.
