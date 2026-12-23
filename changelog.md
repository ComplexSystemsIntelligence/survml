> Release history of survml: new methods, changes and fixes in every version.

Source: https://complexsystemsintelligence.github.io/survml/changelog.html

# Changelog

## Changelog

### 1.0.1 (2026-12-23)

Corrections of the EM algorithm of `ClusterWeightedSurvival` when a cluster is left with almost no events.

- The censored log-likelihood no longer evaluates `0*(-inf)`, which gave NaN and stopped the fit (`survml.distributions`, and the same expression in `survml.cure`).

- A Weibull cluster without events keeps its previous parameters instead of jumping to a default, so the likelihood does not fall.

- Refitting an object no longer starts from the parameters of the previous fit or restart; a larger `n_components` raised an `IndexError`.

- The log-logistic log-density and log-survival are finite in the far tail, where `z**shape` overflowed.

- New attribute `effective_events_`; `fit` warns if a cluster has fewer than two effective events.

Results that may change: fits with several restarts (`n_init>1`) and fits in which a cluster loses its events. The numbers of the gallery and the book are unchanged.

### 1.0 (December 2026)

First release.

- Classical estimators with case weights: Kaplan–Meier (Greenwood variance, log–log intervals, delayed entry), Nelson–Aalen, Aalen–Johansen, k-sample log-rank tests with Fleming–Harrington weights, pairwise tests with Holm’s correction, bootstrap bands (`survml.core`).

- Cluster-weighted mixtures of local survival models with Gaussian and categorical gates fitted by EM, with censoring in the likelihood, Weibull, exponential, log-normal and log-logistic local models, AIC/BIC selection, Takagi–Sugeno fuzzy rules and membership-weighted Kaplan–Meier validation (`survml.mixture`).

- Period-wise frequent itemsets of triggering events, association rules to competing outcomes and cumulative incidence functions (cause-specific and subdistribution forms) for patterns of itemsets (`survml.itemsets`).

- Frequent sequences and sequential rules with time-dependent confidences, chained continuations, bootstrap bands, log-rank comparisons, predictions — and a censoring-aware Aalen–Johansen estimator of the confidence functions (new) (`survml.sequences`, `survml.patterns`).

- Root causes of long durations by Cox regression with factors, likelihood-ratio tests, Holm-adjusted Wald tests, proportional-hazards checks and level durations (`survml.changeover`).

- Fine–Gray regression with robust standard errors (`survml.competing`), pseudo-observation regression for survival probabilities, restricted means and cumulative incidences (`survml.pseudo`), RMST tests and restricted mean time lost (`survml.restricted`), logistic–Weibull mixture cure models (`survml.cure`), survival stacking with any classifier (`survml.stacking`), conformal lower prediction bounds with fixed and adaptive cut-offs (`survml.conformal`), concordance, IPCW Brier score and D-calibration (`survml.metrics`).

- Verified loaders of nine public data sets, simulators with known truth and plots in the house style.
