> Performance measures of survival predictions under censoring. concordance_index() — Harrell’s C (Harrell et al., 1982), the share of comparable pairs ordered correctly by a risk score;

Source: https://complexsystemsintelligence.github.io/survml/api/metrics.html

# Metrics

Performance measures of survival predictions under censoring.

- [`concordance_index()`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.metrics.concordance_index.html#survml.metrics.concordance_index) — Harrell’s C (Harrell et al., 1982), the share of comparable pairs ordered correctly by a risk score;

- [`uno_concordance()`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.metrics.uno_concordance.html#survml.metrics.uno_concordance) — Uno’s C with inverse-probability-of-censoring weights up to a horizon $\tau$ (Uno et al., 2011, Stat. Med. 30: 1105–1117), which does not depend on the censoring distribution;

- [`brier_score()`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.metrics.brier_score.html#survml.metrics.brier_score) and [`integrated_brier_score()`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.metrics.integrated_brier_score.html#survml.metrics.integrated_brier_score) — the IPCW Brier score of predicted survival probabilities (Graf et al., 1999, Stat. Med. 18: 2529–2545);

- [`d_calibration()`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.metrics.d_calibration.html#survml.metrics.d_calibration) — distribution calibration of individual survival curves (Haider et al., 2020, J. Mach. Learn. Res. 21(85): 1–63): the predicted survival probabilities at the observed times are uniform when the curves are calibrated; censored subjects are spread over the bins below their probability.

Concordance, IPCW Brier score, D-calibration.

## Functions

| [`concordance_index`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.metrics.concordance_index.html#survml.metrics.concordance_index)(time, event, risk) | Harrell's C: pairs with $t_i<t_j$, $\delta_i=1$; ties in risk count 1/2. |
|---|---|
| [`uno_concordance`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.metrics.uno_concordance.html#survml.metrics.uno_concordance)(time, event, risk[, tau, ...]) | Uno's IPCW concordance up to `tau`; the censoring curve is fitted on the training data if given. |
| [`brier_score`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.metrics.brier_score.html#survml.metrics.brier_score)(time, event, survival_pred, times) | IPCW Brier score at `times`. |
| [`integrated_brier_score`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.metrics.integrated_brier_score.html#survml.metrics.integrated_brier_score)(time, event, ...) | Brier score integrated over `times` (trapezoidal rule) and divided by the range. |
| [`d_calibration`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.metrics.d_calibration.html#survml.metrics.d_calibration)(time, event, survival_at_time) | D-calibration test of individual survival curves. |
