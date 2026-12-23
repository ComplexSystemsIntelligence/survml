> k-sample log-rank test with optional Fleming–Harrington G^ρ,γ weights. Right-censored sample (any positive code is an event). "fh" uses hat S(t-)^p(1-hat S(t-))^q of the pooled sample;

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.core.logrank_test.html

# survml.core.logrank_test

survml.core.logrank_test(*time*, *event*, *group*, *weights=None*, *weighting='logrank'*, *p=0.0*, *q=0.0*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/core.html#logrank_test)

k-sample log-rank test with optional Fleming–Harrington $G^{\rho,\gamma}$ weights.

Parameters:

**time, event**[array_like](https://numpy.org/doc/stable/glossary.html#term-array_like)

Right-censored sample (any positive code is an event).

**group**[array_like](https://numpy.org/doc/stable/glossary.html#term-array_like)

Group labels.

**weights**[array_like](https://numpy.org/doc/stable/glossary.html#term-array_like), `optional`

Case weights.

**weighting**{“logrank”, “fh”, “wilcoxon”}

`"fh"` uses $\hat S(t-)^p(1-\hat S(t-))^q$ of the pooled sample; `"wilcoxon"` (Gehan–Breslow) weights by the size of the risk set.

Returns:

[`LogRankResult`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.core.LogRankResult.html#survml.core.LogRankResult)

$\chi^2$ statistic with $k-1$ degrees of freedom.
