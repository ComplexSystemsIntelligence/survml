> Static visualizations of the integrated survival analyses (matplotlib). Every function returns the Axes (or Figure) and accepts ax=.

Source: https://complexsystemsintelligence.github.io/survml/api/viz.html

# Static visualizations

Static visualizations of the integrated survival analyses (matplotlib).

Every function returns the `Axes` (or `Figure`) and accepts `ax=`. The house style of the ComplexSystemsIntelligence toolboxes is used: Pannon blue `#285780` for the main curve, the colour-blind-safe Okabe–Ito colours for clusters, causes and rules, gray for context, vermilion for warnings.

Survival curves, mixtures, memberships, confidence functions, forest plots.

## Functions

| [`plot_km`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.viz.plot_km.html#survml.viz.plot_km)(km[, ax, label, color, ci, censor_marks]) | Kaplan–Meier curve with its pointwise confidence band. |
|---|---|
| [`plot_survival_curves`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.viz.plot_survival_curves.html#survml.viz.plot_survival_curves)(times, curves[, ax, ...]) | Several smooth curves on a common time grid (e.g. model predictions). |
| [`plot_cif`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.viz.plot_cif.html#survml.viz.plot_cif)(aj[, ax, names, stacked, colors]) | Cumulative incidence functions of an [`AalenJohansen`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.core.AalenJohansen.html#survml.core.AalenJohansen) fit. |
| [`plot_mixture`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.viz.plot_mixture.html#survml.viz.plot_mixture)(model[, ax, times, show_km, ...]) | Local survival models of a [`ClusterWeightedSurvival`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.mixture.ClusterWeightedSurvival.html#survml.mixture.ClusterWeightedSurvival) with the membership-weighted Kaplan–Meier curves of the training data (validation). |
| [`plot_memberships`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.viz.plot_memberships.html#survml.viz.plot_memberships)(model[, variables, X, ...]) | Gaussian membership functions of the continuous variables (fuzzy rule antecedents). |
| [`plot_confidence_function`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.viz.plot_confidence_function.html#survml.viz.plot_confidence_function)(curves[, ax, colors]) | Time-dependent confidences (DataFrames of `confidence_function`) with bootstrap bands. |
| [`plot_rules`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.viz.plot_rules.html#survml.viz.plot_rules)(rules[, label_cols, value, ax, ...]) | Horizontal bars of the strongest rules. |
| [`plot_forest`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.viz.plot_forest.html#survml.viz.plot_forest)(summary, estimate, lower, upper) | Forest plot of ratios (hazard, subdistribution hazard, odds) with confidence intervals. |
| [`plot_lpb`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.viz.plot_lpb.html#survml.viz.plot_lpb)(lpb, time[, event, ax, true_time]) | Lower prediction bounds against the observed (or true) times. |
| [`plot_miscoverage`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.viz.plot_miscoverage.html#survml.viz.plot_miscoverage)(conformal[, ax]) | Weighted miscoverage estimate α̂(a) of the adaptive conformal method and the chosen â. |
| [`plot_cure`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.viz.plot_cure.html#survml.viz.plot_cure)(model, time, event[, ax, times]) | Kaplan–Meier curve with the fitted population survival and the cure plateau. |
| [`plot_level_durations`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.viz.plot_level_durations.html#survml.viz.plot_level_durations)(table[, ax, color]) | Median durations of the levels of a factor (from `DurationRootCause.level_durations()`). |
| [`plot_pattern_cif`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.viz.plot_pattern_cif.html#survml.viz.plot_pattern_cif)(curves[, ax, colors]) | Step plot of period-wise cumulative incidence curves (baseline and pattern segments). |
| [`plot_brier`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.viz.plot_brier.html#survml.viz.plot_brier)(times, scores[, ax]) | Brier score curves of several models. |
