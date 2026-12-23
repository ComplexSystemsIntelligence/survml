> Integrated survival analysis and machine learning: cluster-weighted Weibull mixtures with fuzzy rules, itemset- and sequence-based time-dependent rules for competing risks, Fine-Gray regression, pseudo-observations, RMST, mixture cure models, survival stacking and conformal lower prediction bounds.

Source: https://complexsystemsintelligence.github.io/survml/

# survml: integrated survival analysis and machine learning

![survml](https://complexsystemsintelligence.github.io/survml/_images/banner.png)

**survml** integrates survival analysis with machine learning. Survival analysis says how long it takes until an event; the integrated methods say which groups behave differently, which combinations of earlier events trigger an outcome, which pathway leads where and how fast, and what makes a process step long. The package implements the methods of the Complex Systems Intelligence group of the University of Pannonia, generalizes them to censored data, and adds recent survival methods that have no Python implementation elsewhere. Every method is demonstrated on public data.

Classical building blocks

Weighted Kaplan–Meier, Nelson–Aalen and Aalen–Johansen estimators, log-rank tests with Fleming–Harrington weights, bootstrap bands.

[Classical estimators](https://complexsystemsintelligence.github.io/survml/api/core.html)

Mixtures of local models

Cluster-weighted Weibull mixtures with Gaussian and categorical gates, EM with censoring, AIC/BIC, Takagi–Sugeno fuzzy rules.

[Mixtures of local survival models](https://complexsystemsintelligence.github.io/survml/api/mixture.html)

Itemsets and competing risks

Frequent itemsets of triggering events per period, rules to competing outcomes, cumulative incidences of patterns.

[Itemsets and competing risks](https://complexsystemsintelligence.github.io/survml/api/itemsets.html)

Time-dependent confidences

Frequent sequences and sequential rules whose confidences are functions of time, with bootstrap bands and censoring-aware estimates.

[Time-dependent confidences](https://complexsystemsintelligence.github.io/survml/api/sequences.html)

Competing-risks regression

Fine–Gray regression, pseudo-observations, restricted mean time lost.

[Fine-Gray regression](https://complexsystemsintelligence.github.io/survml/api/competing.html)

Beyond the classical toolbox

RMST tests, mixture cure models, survival stacking, conformal lower prediction bounds, concordance, Brier score, D-calibration.

[Conformal bounds](https://complexsystemsintelligence.github.io/survml/api/conformal.html)

Root causes of durations

Cox regression of setup and process times with factor tests and excess durations.

[Root causes of durations](https://complexsystemsintelligence.github.io/survml/api/changeover.html)

Example gallery

One worked example per method on public data, runnable as notebooks.

[Example gallery](https://complexsystemsintelligence.github.io/survml/auto_examples/index.html)

The book

*Integrated Survival Analysis and Machine Learning in Python* — the theory behind every function (PDF, CC BY 4.0).

[The book](https://complexsystemsintelligence.github.io/survml/book.html)

```bash
pip install survml

```
