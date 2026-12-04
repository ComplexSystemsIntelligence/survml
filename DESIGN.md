# survml — design contract

This document fixes the notation, the API conventions and the organisation of
the code. Every module, docstring, example and book chapter follows it. The
visual identity and the book conventions are shared with the sister projects of
ComplexSystemsIntelligence (`srdkit`, `tcdtree`, `fuzzyclust`, ...).

## 1. Notation (docstrings, Sphinx and the book)

| Symbol | Meaning | Code name |
|---|---|---|
| $t_n$, $\delta_n$ | observed time, event code (0 censored, $c=1,\dots,C$ causes) | `time`, `event` |
| $t_f$, $N_f$, $m_f$ | distinct times, risk set, events (sums of weights) | `survival_table` |
| $S$, $\Lambda$, $\mathrm{CIF}_c$ | survival, cumulative hazard, cumulative incidence | `KaplanMeier`, `NelsonAalen`, `AalenJohansen` |
| $\omega_j$, $\theta_j$, $\beta_j$ | weight, Weibull scale and shape of cluster $j$ | `weights_`, `scales_`, `shapes_` |
| $\mathbf v_j$, $\mathbf F_j$ | centre and covariance of the Gaussian gate | `means_`, `covariances_` |
| $r_{nj}=p(j\mid t_n,\mathbf x_n)$ | posterior memberships | `responsibilities_` |
| $\mathrm{supp}$, $\mathrm{conf}$ | support (fraction), confidence of a rule | `support`, `confidence` |
| $\Delta t$ | elapsed time from the antecedent to the consequent | `elapsed_times` |
| $\mathrm{conf}(\cdot,t)$ | time-dependent confidence | `confidence_function` |
| $\hat L(\mathbf x)$ | conformal lower prediction bound | `ConformalSurvival.predict` |

## 2. API conventions

* Estimators: parameters in the constructor, `fit(...)` returns `self`, fitted
  attributes end with `_`; tables are pandas DataFrames.
* Event codes everywhere: `0` = censored, `1, 2, ...` = causes. Boolean arrays are accepted.
* Covariates are NumPy arrays or DataFrames; continuous (`Xc`) and discrete
  (`Xd`) variables are passed separately where the model treats them differently.
* Every method cites its source in the module docstring; additions of survml
  are marked "(new)".
* Plotting functions live in `survml.viz`, return the matplotlib axes (or
  figure) and accept `ax=`; colours: Pannon blue `#285780` for the main curve,
  Okabe–Ito colours for clusters, causes and rules, vermilion `#D55E00` for misses.
* Examples carry `# [snippet:name]` markers from which the book extracts listings.

## 3. Organisation

```
src/survml/     core, distributions, mixture, patterns, itemsets, sequences,
                changeover, competing, pseudo, restricted, cure, stacking,
                conformal, metrics, simulate, datasets/, viz/
examples/       sphinx-gallery scripts by book chapter (01_basics ... 07_durations)
tests/          cross-checks against lifelines / scikit-survival and simulations
docs/           Sphinx site (gallery, API, book page); docs/_extra holds the book PDF
book/           LaTeX source of the companion book, figures built from examples
notebooks/      Colab tour (tools/make_notebook.py)
```
