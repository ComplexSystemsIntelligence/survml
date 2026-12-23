# A API reference

> This appendix lists every public class and function of survml, module by module, with the first sentence of its docstring.

Source: https://complexsystemsintelligence.github.io/survml/book/a-api-reference.html

# A API reference

This appendix lists every public class and function of `survml`, module by module, with the first sentence of its docstring. The lists are generated from the public names of each module by `book/build_api_appendix.py`, so they are complete by construction; the full signatures, parameters, and attributes are in the online documentation and in the docstrings (`help(survml.ClusterWeightedSurvival)`). The conventions of the API are described in section [1.3](https://complexsystemsintelligence.github.io/survml/book/01-integrated-survival-analysis.html#sec:intro:package); the notation of the docstrings is the one of the chapters.

## `survml`: Top-level classes and functions

| Name | Kind | Description |
|---|---|---|
| `KaplanMeier` | class | Kaplan–Meier product-limit estimator with weights and delayed entry |
| `NelsonAalen` | class | Nelson–Aalen estimator of the cumulative hazard $\hat\Lambda(t)=\sum_{t_f\le t} m_f/N_f$ |
| `AalenJohansen` | class | Aalen–Johansen estimator of the cumulative incidence functions |
| `logrank_test` | function | k-sample log-rank test with optional Fleming–Harrington $G^{\rho,\gamma}$ weights |
| `pairwise_logrank` | function | All pairwise log-rank tests, with Holm’s correction for multiple testing |
| `bootstrap_band` | function | Percentile bootstrap band of a curve-valued statistic |
| `ClusterWeightedSurvival` | class | Mixture of local parametric survival models with Gaussian and categorical gates |
| `select_n_components` | function | Fit mixtures with several numbers of clusters and compare AIC and BIC |
| `PeriodItemsetSurvival` | class | Frequent itemsets of triggering events per period, rules to competing outcomes and CIFs |
| `discrete_cif` | function | Cumulative incidence of cause from per-period risk sets and event counts |
| `FrequentSequenceSurvival` | class | Frequent sequence mining with time-dependent confidences of event continuations |
| `SequentialRuleSurvival` | class | Sequential rules $X\Rightarrow Y$ with time-dependent support and confidence |
| `frequent_itemsets` | function | Apriori on a list of transactions (iterables of hashable items) |
| `frequent_sequences` | function | Frequent sequences of single events (PrefixSpan with earliest embeddings) |
| `sequential_rules` | function | Sequential rules $X\Rightarrow Y$ between unordered event sets |
| `build_traces` | function | Convert an event log (one row per event) into Trace objects |
| `DurationRootCause` | class | Cox-regression analysis of the factors behind long durations |
| `FineGray` | class | Fine–Gray proportional subdistribution hazards regression |
| `PseudoRegression` | class | Generalized estimating equations on pseudo-observations |
| `pseudo_observations` | function | Jackknife pseudo-observations |
| `rmst` | function | Kaplan–Meier RMST up to tau and its standard error: (rmst, se) |
| `rmst_test` | function | Two-sample comparison of RMST: difference and ratio with Wald confidence intervals |
| `rmtl` | function | Restricted mean time lost to cause: $\int_0^\tau\widehat{\mathrm{CIF}}_c(u)du$ |
| `MixtureCure` | class | Logistic–Weibull mixture cure model fitted by EM |
| `SurvivalStacking` | class | Discrete-time survival model learned by any probabilistic classifier |
| `ConformalSurvival` | class | Conformal lower prediction bounds for survival times under Type I censoring |
| `CensoringModel` | class | Distribution regression of a fully observed censoring time: $\hat P(C\ge c\mid\mathbf x)$ |
| `concordance_index` | function | Harrell’s C: pairs with $t_i<t_j$, $\delta_i=1$; ties in risk count 1/2 |
| `uno_concordance` | function | Uno’s IPCW concordance up to tau; the censoring curve is fitted on the training data if given |
| `brier_score` | function | IPCW Brier score at times |
| `integrated_brier_score` | function | Brier score integrated over times (trapezoidal rule) and divided by the range |
| `d_calibration` | function | D-calibration test of individual survival curves |

## `survml.core`: Classical estimators with weights

| Name | Kind | Description |
|---|---|---|
| `KaplanMeier` | class | Kaplan–Meier product-limit estimator with weights and delayed entry |
| `NelsonAalen` | class | Nelson–Aalen estimator of the cumulative hazard $\hat\Lambda(t)=\sum_{t_f\le t} m_f/N_f$ |
| `AalenJohansen` | class | Aalen–Johansen estimator of the cumulative incidence functions |
| `LogRankResult` | class | Result of logrank_test |
| `logrank_test` | function | k-sample log-rank test with optional Fleming–Harrington $G^{\rho,\gamma}$ weights |
| `pairwise_logrank` | function | All pairwise log-rank tests, with Holm’s correction for multiple testing |
| `survival_table` | function | Risk-set table at the distinct observed times |
| `bootstrap_band` | function | Percentile bootstrap band of a curve-valued statistic |

## `survml.distributions`: Parametric lifetime distributions

| Name | Kind | Description |
|---|---|---|
| `Lifetime` | class | Base class: a two-parameter (scale, shape) lifetime distribution |
| `get_distribution` | function | A distribution object from its name (or the object itself) |
| `DISTRIBUTIONS` | constant | dict constant |

## `survml.mixture`: Cluster-weighted mixtures of local survival models

| Name | Kind | Description |
|---|---|---|
| `ClusterWeightedSurvival` | class | Mixture of local parametric survival models with Gaussian and categorical gates |
| `select_n_components` | function | Fit mixtures with several numbers of clusters and compare AIC and BIC |
| `FuzzyRule` | class | One rule of the fuzzy rule base read from a fitted mixture |

## `survml.patterns`: Frequent itemsets, frequent sequences and sequential rules

| Name | Kind | Description |
|---|---|---|
| `frequent_itemsets` | function | Apriori on a list of transactions (iterables of hashable items) |
| `frequent_sequences` | function | Frequent sequences of single events (PrefixSpan with earliest embeddings) |
| `sequential_rules` | function | Sequential rules $X\Rightarrow Y$ between unordered event sets |
| `Trace` | class | One case: its events in time order and the end of its observation |
| `build_traces` | function | Convert an event log (one row per event) into Trace objects |

## `survml.itemsets`: Itemset-based association rules and competing risks

| Name | Kind | Description |
|---|---|---|
| `PeriodItemsetSurvival` | class | Frequent itemsets of triggering events per period, rules to competing outcomes and CIFs |
| `discrete_cif` | function | Cumulative incidence of cause from per-period risk sets and event counts |

## `survml.sequences`: Time-dependent confidences of sequences and sequential rules

| Name | Kind | Description |
|---|---|---|
| `FrequentSequenceSurvival` | class | Frequent sequence mining with time-dependent confidences of event continuations |
| `SequentialRuleSurvival` | class | Sequential rules $X\Rightarrow Y$ with time-dependent support and confidence |
| `embed` | function | Positions of the earliest embedding of seq in trace (None if absent) |

## `survml.changeover`: Root causes of long durations

| Name | Kind | Description |
|---|---|---|
| `DurationRootCause` | class | Cox-regression analysis of the factors behind long durations |

## `survml.competing`: Fine-Gray regression

| Name | Kind | Description |
|---|---|---|
| `FineGray` | class | Fine–Gray proportional subdistribution hazards regression |

## `survml.pseudo`: Pseudo-observations

| Name | Kind | Description |
|---|---|---|
| `pseudo_observations` | function | Jackknife pseudo-observations |
| `PseudoRegression` | class | Generalized estimating equations on pseudo-observations |

## `survml.restricted`: Restricted mean survival time and time lost

| Name | Kind | Description |
|---|---|---|
| `rmst` | function | Kaplan–Meier RMST up to tau and its standard error: (rmst, se) |
| `rmst_test` | function | Two-sample comparison of RMST: difference and ratio with Wald confidence intervals |
| `rmtl` | function | Restricted mean time lost to cause: $\int_0^\tau\widehat{\mathrm{CIF}}_c(u)du$ |
| `RMSTComparison` | class | Result of rmst_test |

## `survml.cure`: Mixture cure models

| Name | Kind | Description |
|---|---|---|
| `MixtureCure` | class | Logistic–Weibull mixture cure model fitted by EM |

## `survml.stacking`: Survival stacking

| Name | Kind | Description |
|---|---|---|
| `SurvivalStacking` | class | Discrete-time survival model learned by any probabilistic classifier |
| `stack` | function | Build the stacked (person-period) data set |

## `survml.conformal`: Conformal lower prediction bounds

| Name | Kind | Description |
|---|---|---|
| `CensoringModel` | class | Distribution regression of a fully observed censoring time: $\hat P(C\ge c\mid\mathbf x)$ |
| `ConformalSurvival` | class | Conformal lower prediction bounds for survival times under Type I censoring |

## `survml.metrics`: Performance measures

| Name | Kind | Description |
|---|---|---|
| `concordance_index` | function | Harrell’s C: pairs with $t_i<t_j$, $\delta_i=1$; ties in risk count 1/2 |
| `uno_concordance` | function | Uno’s IPCW concordance up to tau; the censoring curve is fitted on the training data if given |
| `brier_score` | function | IPCW Brier score at times |
| `integrated_brier_score` | function | Brier score integrated over times (trapezoidal rule) and divided by the range |
| `d_calibration` | function | D-calibration test of individual survival curves |

## `survml.simulate`: Simulated data

| Name | Kind | Description |
|---|---|---|
| `make_weibull_mixture` | function | Mixture of Weibull clusters with Gaussian (x0, x1) and categorical (d0) gates |
| `make_period_events` | function | Subjects with failed items per period and outcomes 1 = dropout, 2 = graduation, 0 = censored |
| `make_event_log` | function | Traces starting with A (70 %) or Q; A continues with B with probability p_b after an exponential delay, B with C; death is terminal; administrative censoring |
| `make_competing_risks` | function | Fine and Gray (1999) design: $F_1(t\|x)=1-[1-p(1-e^{-t})]^{\exp(x^\top\beta)}$ |
| `make_cure` | function | Logistic incidence on z, Weibull PH latency on x |
| `make_type1_censored` | function | Log-normal-type times depending on a; censoring times depending on b, observed for all |

## `survml.datasets`: Public data sets

| Name | Kind | Description |
|---|---|---|
| `data_home` | function | Folder of the downloaded files: path, $SURVML_DATA or ~/.cache/survml |
| `fetch` | function | Download url once into the data folder and verify its SHA-256 (a mismatch warns) |
| `load_rotterdam` | function | Rotterdam breast cancer cohort (2982 patients; Royston and Altman, 2013) |
| `load_veteran` | function | Veterans’ Administration lung cancer trial (137 patients; Kalbfleisch and Prentice, 1980) |
| `load_melanoma` | function | Malignant melanoma after surgery (205 patients, Odense; Andersen et al., 1993) |
| `load_mgus2` | function | Monoclonal gammopathy (1384 patients, Mayo Clinic; Kyle et al., 2002) |
| `load_prostate_survival` | function | Prostate cancer patients from SEER (14294; Lu-Yao et al., 2009), via the asaur package |
| `load_ebmt4` | function | Patient pathways after allogeneic stem cell transplantation (2279 patients, EBMT; de Wreede et al., 2011) |
| `load_pbcseq` | function | Mayo Clinic primary biliary cholangitis, sequential visits (312 patients; Murtaugh et al., 1994) |
| `load_capacitor` | function | Accelerated life test of 64 glass capacitors at 4 voltages $\times$ 2 temperatures (Meeker and Escobar, 1998) |
| `load_oulad` | function | Open University Learning Analytics Dataset (32 593 registrations, 22 module presentations) |
| `oulad_withdrawal` | function | Time to withdrawal of the students who started a module presentation (Type I censoring) |
| `oulad_periods` | function | OULAD as periods of period_days for PeriodItemsetSurvival |
| `oulad_event_log` | function | OULAD as an event log: assessment results and withdrawal with days since the module start |
| `pbcseq_periods` | function | PBC visits as yearly periods for PeriodItemsetSurvival |

## `survml.viz`: Static visualizations

| Name | Kind | Description |
|---|---|---|
| `plot_km` | function | Kaplan–Meier curve with its pointwise confidence band |
| `plot_survival_curves` | function | Several smooth curves on a common time grid (e.g. model predictions) |
| `plot_cif` | function | Cumulative incidence functions of an AalenJohansen fit |
| `plot_mixture` | function | Local survival models of a ClusterWeightedSurvival with the membership-weighted Kaplan–Meier curves of the training data (validation) |
| `plot_memberships` | function | Gaussian membership functions of the continuous variables (fuzzy rule antecedents) |
| `plot_confidence_function` | function | Time-dependent confidences (DataFrames of confidence_function) with bootstrap bands |
| `plot_rules` | function | Horizontal bars of the strongest rules |
| `plot_forest` | function | Forest plot of ratios (hazard, subdistribution hazard, odds) with confidence intervals |
| `plot_lpb` | function | Lower prediction bounds against the observed (or true) times |
| `plot_miscoverage` | function | Weighted miscoverage estimate $\alpha$̂(a) of the adaptive conformal method and the chosen â |
| `plot_cure` | function | Kaplan–Meier curve with the fitted population survival and the cure plateau |
| `plot_level_durations` | function | Median durations of the levels of a factor (from level_durations) |
| `plot_pattern_cif` | function | Step plot of period-wise cumulative incidence curves (baseline and pattern segments) |
| `plot_brier` | function | Brier score curves of several models |
