> D-calibration test of individual survival curves. survival_at_time holds hat S(t_imidmathbf x_i) of every subject at its own observed time.

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.metrics.d_calibration.html

# survml.metrics.d_calibration

survml.metrics.d_calibration(*time*, *event*, *survival_at_time*, *n_bins=10*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/metrics.html#d_calibration)

D-calibration test of individual survival curves.

`survival_at_time` holds $\hat S(t_i\mid\mathbf x_i)$ of every subject at its own observed time. Returns the bin proportions, the $\chi^2$ statistic with `n_bins-1` degrees of freedom and its p-value (calibrated: large p).
