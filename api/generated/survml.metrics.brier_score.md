> IPCW Brier score at times. survival_pred has shape (n, len(times)): hat S(t_kmidmathbf x_i).

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.metrics.brier_score.html

# survml.metrics.brier_score

survml.metrics.brier_score(*time*, *event*, *survival_pred*, *times*, *time_train=None*, *event_train=None*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/metrics.html#brier_score)

IPCW Brier score at `times`.

`survival_pred` has shape (n, len(times)): $\hat S(t_k\mid\mathbf x_i)$.
