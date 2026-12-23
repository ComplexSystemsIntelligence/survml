> Percentile bootstrap band of a curve-valued statistic. statistic(idx) receives the indices of a bootstrap sample (sample_size units drawn with replacement from range(n); default n) and returns the curve on a fixed grid.

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.core.bootstrap_band.html

# survml.core.bootstrap_band

survml.core.bootstrap_band(*statistic*, *n*, *n_boot=200*, *alpha=0.05*, *sample_size=None*, *random_state=None*, *grid=None*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/core.html#bootstrap_band)

Percentile bootstrap band of a curve-valued statistic.

`statistic(idx)` receives the indices of a bootstrap sample (`sample_size` units drawn with replacement from `range(n)`; default `n`) and returns the curve on a fixed grid. Returns `(lower,upper,draws)` with the $\alpha/2$ and $1-\alpha/2$ pointwise percentiles (Efron and Tibshirani, 1993), as used for the time-dependent confidence functions of Csalódi et al. (2024).
