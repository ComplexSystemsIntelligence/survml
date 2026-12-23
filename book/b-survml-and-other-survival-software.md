# B survml and other survival software

> This appendix places survml among the survival analysis packages for Python and lists the original implementations of the integrated methods, so that published analyses can be reproduced and the right tool can be chosen for each…

Source: https://complexsystemsintelligence.github.io/survml/book/b-survml-and-other-survival-software.html

# B survml and other survival software

This appendix places `survml` among the survival analysis packages for Python and lists the original implementations of the integrated methods, so that published analyses can be reproduced and the right tool can be chosen for each task. The addresses were valid in December 2026.

## The original implementations

The algorithms of chapters [3](https://complexsystemsintelligence.github.io/survml/book/03-mixtures-of-local-survival-models.html#ch:mixture), [4](https://complexsystemsintelligence.github.io/survml/book/04-frequent-itemsets-and-competing-risks.html#ch:itemsets), [5](https://complexsystemsintelligence.github.io/survml/book/05-sequential-patterns-with-time-dependent.html#ch:sequences) and [8](https://complexsystemsintelligence.github.io/survml/book/08-root-causes-of-long-durations.html#ch:durations) were developed in MATLAB. The code of the time-dependent frequent sequence mining, with a demonstration on synthesized data, is available at [https://github.com/CsalodiR/Time_dependent_sequential_pattern](https://github.com/CsalodiR/Time_dependent_sequential_pattern) [[5](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-csalodi2024kbs)]; the sequential rule-based version used the RuleGrowth implementation of the SPMF library [[49](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-fournier2015rulegrowth), [6](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-csalodi2024methodsx)]. `survml` re-implements all methods in Python without these dependencies; the differences — censoring in the mixture likelihood, the free-parameter count of the information criteria, the weighted subdistribution form and the censoring-aware confidence functions — are marked “new” in the text and in the docstrings, and the original estimators remain available (`estimator="support"`, `method="sd"`).

## Python packages

| Package | Scope and relation to `survml` |
|---|---|
| `lifelines` [[22](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-davidsonpilon2019)] | Kaplan–Meier, Nelson–Aalen, Aalen–Johansen, parametric and Cox models, log-rank tests. `survml` depends on it for the Cox model and reproduces its non-parametric estimators (with weights and delayed entry) to machine precision. |
| `scikit-survival` [[23](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-polsterl2020)] | Cox models with penalties, survival trees and random survival forests [[64](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-ishwaran2008)], gradient boosting, survival SVMs, cumulative incidence, concordance and Brier score. `survml`’s metrics agree with it; its models can be wrapped for `ConformalSurvival`. |
| `pycox`, `torchsurv`, `auton-survival` | Deep survival models, among them Deep Survival Machines [[42](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-nagpal2021)], a neural relative of the mixtures of chapter [3](https://complexsystemsintelligence.github.io/survml/book/03-mixtures-of-local-survival-models.html#ch:mixture). |
| `pydts`, `hazardous` | Discrete-time competing risks and gradient boosting for competing risks. |
| `survshap`, `SurvivalEVAL` | Explanations of survival models and further evaluation measures (D-calibration among them). |
| `survml` | The integrated methods of the book (mixtures with fuzzy rules, itemsets and sequential patterns with competing risks and time-dependent confidences, root-cause analysis of durations) and methods without a Python implementation elsewhere: Fine–Gray regression, pseudo-observation regression, RMST tests and RMTL, mixture cure models with covariates, survival stacking, conformal lower prediction bounds. |

## R

The R ecosystem covers several methods of the book: `cmprsk` and `riskRegression` fit the Fine–Gray model, `pseudo` and `eventglm` compute pseudo-observations, `survRM2` compares restricted means, `smcure` and `flexsurvcure` fit cure models, and `mstate` analyses multi-state models [[27](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-dewreede2011)]. The data sets of the book come from R packages through the Rdatasets collection [[24](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-rdatasets)].
