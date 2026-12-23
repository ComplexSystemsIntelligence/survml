> Classical non-parametric building blocks of the integrated methods. Every integrated algorithm of survml ends in one of three empirical estimators, and this module implements them once, with case weights, so that cluster…

Source: https://complexsystemsintelligence.github.io/survml/api/core.html

# Classical estimators

Classical non-parametric building blocks of the integrated methods.

Every integrated algorithm of `survml` ends in one of three empirical estimators, and this module implements them once, with case weights, so that cluster memberships, bootstrap multiplicities and inverse-probability weights can enter directly:

- [`KaplanMeier`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.core.KaplanMeier.html#survml.core.KaplanMeier) — the product-limit estimator of the survival function $S(t)=\prod_{t_f\le t}(1-m_f/N_f)$ (Kaplan and Meier, 1958), with Greenwood variance, log–log confidence intervals, quantiles, restricted means and optional left truncation (delayed entry);

- [`NelsonAalen`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.core.NelsonAalen.html#survml.core.NelsonAalen) — the cumulative hazard $\Lambda(t)=\sum_{t_f\le t} m_f/N_f$;

- [`AalenJohansen`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.core.AalenJohansen.html#survml.core.AalenJohansen) — cumulative incidence functions of competing risks, $\mathrm{CIF}_c(t)=\sum_{t_f\le t} S(t_{f-1})\,m_{c,f}/N_f$ (Aalen and Johansen, 1978);

- [`logrank_test()`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.core.logrank_test.html#survml.core.logrank_test) — the k-sample log-rank test with Fleming–Harrington weights, and [`pairwise_logrank()`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.core.pairwise_logrank.html#survml.core.pairwise_logrank) with Holm’s correction;

- [`bootstrap_band()`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.core.bootstrap_band.html#survml.core.bootstrap_band) — percentile bands of any curve-valued statistic.

The results are checked against `lifelines` and `sksurv` in the test suite. Event codes follow one convention throughout the package: `0` is censoring, `1,2,...` are the causes of failure.

Weighted Kaplan-Meier, Nelson-Aalen, Aalen-Johansen, log-rank tests, bootstrap bands.

## Classes

| [`KaplanMeier`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.core.KaplanMeier.html#survml.core.KaplanMeier)([conf_level]) | Kaplan–Meier product-limit estimator with weights and delayed entry. |
|---|---|
| [`NelsonAalen`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.core.NelsonAalen.html#survml.core.NelsonAalen)() | Nelson–Aalen estimator of the cumulative hazard $\hat\Lambda(t)=\sum_{t_f\le t} m_f/N_f$. |
| [`AalenJohansen`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.core.AalenJohansen.html#survml.core.AalenJohansen)() | Aalen–Johansen estimator of the cumulative incidence functions. |
| [`LogRankResult`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.core.LogRankResult.html#survml.core.LogRankResult)(statistic, df, p_value, ...[, ...]) | Result of [`logrank_test()`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.core.logrank_test.html#survml.core.logrank_test). |

## Functions

| [`logrank_test`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.core.logrank_test.html#survml.core.logrank_test)(time, event, group[, weights, ...]) | k-sample log-rank test with optional Fleming–Harrington $G^{\rho,\gamma}$weights. |
|---|---|
| [`pairwise_logrank`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.core.pairwise_logrank.html#survml.core.pairwise_logrank)(time, event, group[, ...]) | All pairwise log-rank tests, with Holm's correction for multiple testing. |
| [`survival_table`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.core.survival_table.html#survml.core.survival_table)(time[, event, weights, entry]) | Risk-set table at the distinct observed times. |
| [`bootstrap_band`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.core.bootstrap_band.html#survml.core.bootstrap_band)(statistic, n[, n_boot, ...]) | Percentile bootstrap band of a curve-valued statistic. |
