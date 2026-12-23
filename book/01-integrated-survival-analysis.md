# 1 Integrated survival analysis

> This chapter explains why survival analysis and machine learning should be integrated rather than used side by side, gives an overview of the methods of the book and of the survml package that implements them, introduces the…

Source: https://complexsystemsintelligence.github.io/survml/book/01-integrated-survival-analysis.html

# 1 Integrated survival analysis

This chapter explains why survival analysis and machine learning should be integrated rather than used side by side, gives an overview of the methods of the book and of the `survml` package that implements them, introduces the public data sets of the case studies and shows a first analysis in a few lines of code.

## 1.1 Why integrate?

Survival analysis studies the time $T$ until an event and its distribution, described equivalently by the survival function $S(t)=P(T>t)$, the hazard or the cumulative incidence (chapter [2](https://complexsystemsintelligence.github.io/survml/book/02-classical-building-blocks.html#ch:found)). Its distinguishing feature is *censoring*: for some subjects the event has not happened when the observation ends, and their time is known only to exceed the end of follow-up. Discarding them biases every estimate; treating their censoring time as an event time biases it in the other direction. The product-limit estimator of Kaplan and Meier [[8](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-kaplan1958)] and the proportional hazards model of Cox [[9](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-cox1972)] solved this problem for the two most common questions — how the survival curve looks, and how covariates shift it — and became the standard tools of medicine, reliability engineering and the social sciences [[10](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-kalbfleisch2002), [11](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-klein2003), [12](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-andersen1993)].

These tools describe a population; they do not discover its structure. A Kaplan–Meier curve stratified by a categorical variable cannot handle continuous variables without arbitrary cut points. A Cox model assumes that every covariate multiplies the hazard by the same factor at all times, an assumption that fails as soon as the population is a mixture of groups with different dynamics. Neither of them looks at the *events* that precede the outcome: the courses a student fails, the diagnoses that precede a stroke, the order in which complications appear after a transplantation.

Machine learning offers exactly what is missing: clustering finds the groups, frequent pattern mining finds the event combinations and sequences, classifiers learn non-linear risk functions. Used naively, however, these methods ignore censoring: a cluster algorithm does not know that a short follow-up is not a short life, and the confidence of an association rule does not know that the consequent may still come. The methods of this book integrate the two worlds so that the machine learning model and the survival model are estimated together, and the logic of risk sets and censoring is kept [[13](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-wang2019)].

## 1.2 Overview of the methods

Figure [1.1](https://complexsystemsintelligence.github.io/survml/book/01-integrated-survival-analysis.html#fig:intro:map) places the methods of the book on a map. The classical estimators (chapter [2](https://complexsystemsintelligence.github.io/survml/book/02-classical-building-blocks.html#ch:found)) are the common ground: every integrated algorithm ends in a Kaplan–Meier curve, an Aalen–Johansen cumulative incidence or a parametric likelihood, and `survml` implements them once, with case weights, so that cluster memberships, bootstrap multiplicities and inverse-probability weights can enter directly.

![Figure 1.1. The methods of the book. Each integrated algorithm takes a different kind of data, couples a machine learning model with a survival estimator and re](https://complexsystemsintelligence.github.io/survml/book/pics/01_introduction-tikz-1.svg)Figure 1.1. The methods of the book. Each integrated algorithm takes a different kind of data, couples a machine learning model with a survival estimator and returns an interpretable result. All of them rest on the classical estimators of the core, and the methods beyond the classical toolbox complete the analysis of competing risks, restricted means, cured fractions and prediction bounds.

##### 1.2.0.0.1 Mixtures of local survival models

(chapter [3](https://complexsystemsintelligence.github.io/survml/book/03-mixtures-of-local-survival-models.html#ch:mixture)). A heterogeneous population is a mixture of homogeneous groups, each with its own Weibull survival and its own region in the space of the explanatory variables. Expectation–maximization estimates both at once; with independent variables every cluster becomes a Takagi–Sugeno fuzzy rule *if age is around 45 and the tumour is large, then $S(t)=\exp[-(t/6.7)^{0.99}]$*.

##### 1.2.0.0.2 Frequent itemsets and competing risks

(chapter [4](https://complexsystemsintelligence.github.io/survml/book/04-frequent-itemsets-and-competing-risks.html#ch:itemsets)). When subjects are followed over periods — semesters, years of follow-up — the triggering events of each period form an itemset. Association rules from frequent itemsets to the competing outcomes give their supports and confidences, and these numbers alone determine the cumulative incidence of an outcome for the subjects that share a pattern of events.

##### 1.2.0.0.3 Sequential patterns with time-dependent confidences

(chapter [5](https://complexsystemsintelligence.github.io/survml/book/05-sequential-patterns-with-time-dependent.html#ch:sequences)). A frequent sequence $\langle A\to B\rangle$ with confidence 0.6 says that $B$ follows $A$ in 60 % of the cases, but not when. Survival analysis of the elapsed times turns the confidence into a function of time, with bootstrap bands, log-rank comparisons and, new in this book, an estimator that handles censoring and terminal events.

##### 1.2.0.0.4 Root causes of long durations

(chapter [8](https://complexsystemsintelligence.github.io/survml/book/08-root-causes-of-long-durations.html#ch:durations)). A changeover time is a survival time whose end is the event. Cox regression with the products and operators as factors finds the levels that significantly prolong it.

##### 1.2.0.0.5 Beyond the classical toolbox

(chapters [6](https://complexsystemsintelligence.github.io/survml/book/06-competing-risks-regression.html#ch:competing) and [7](https://complexsystemsintelligence.github.io/survml/book/07-beyond-the-classical-toolbox.html#ch:beyond)). The Fine–Gray model [[14](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-fine1999)] regresses the cumulative incidence of a competing risk; pseudo-observations [[15](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-andersen2003), [16](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-andersen2010)] make any survival quantity a regression target; the restricted mean survival time [[17](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-royston2013rmst)] replaces the hazard ratio when hazards cross; mixture cure models [[18](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-amico2018)] separate whether from when; survival stacking [[19](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-craig2025)] lets any classifier learn a hazard; conformal inference [[20](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-candes2023), [21](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-gui2024)] wraps any survival model into lower prediction bounds with a coverage guarantee. None of these methods has a Python implementation in the established packages `lifelines` [[22](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-davidsonpilon2019)] and `scikit-survival` [[23](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-polsterl2020)].

## 1.3 The survml package

`survml` is a pure Python package built on NumPy, SciPy, pandas, scikit-learn and matplotlib; it uses `lifelines` for the Cox model. It is installed with

```
pip install survml
```

Table [1.1](https://complexsystemsintelligence.github.io/survml/book/01-integrated-survival-analysis.html#tab:intro:modules) lists its modules. The estimators follow the conventions of scikit-learn where they fit: parameters are set in the constructor, `fit` returns the estimator, fitted attributes end with an underscore, and results are pandas tables. Event codes are uniform: 0 is censoring, $1,2,\dots$ are the causes of failure. Plots are in `survml.viz`; every function returns the matplotlib axes and accepts `ax=`.

Table 1.1. Modules of `survml`.
| Module | Contents |
|---|---|
| `core` | weighted Kaplan–Meier, Nelson–Aalen, Aalen–Johansen, log-rank tests, bootstrap bands |
| `distributions` | Weibull, exponential, log-normal and log-logistic models for weighted censored data |
| `mixture` | cluster-weighted mixtures of local survival models, fuzzy rules |
| `patterns` | frequent itemsets, frequent sequences, sequential rules |
| `itemsets` | period-wise itemsets, rules to competing outcomes, cumulative incidences |
| `sequences` | time-dependent confidences of sequences and sequential rules |
| `changeover` | root causes of long durations by Cox regression |
| `competing`, `pseudo`, `restricted` | Fine–Gray regression, pseudo-observations, RMST and RMTL |
| `cure`, `stacking`, `conformal` | mixture cure models, survival stacking, conformal bounds |
| `metrics` | concordance, Brier score, D-calibration |
| `datasets`, `simulate`, `viz` | public data, simulators with known truth, plots |

## 1.4 The data of the book

The case studies use public data only (table [1.2](https://complexsystemsintelligence.github.io/survml/book/01-integrated-survival-analysis.html#tab:intro:data)). The loaders of `survml.datasets` download every file once into a local folder, verify its SHA-256 checksum and return tidy tables; the medical and reliability data come from the R packages `survival`, `mstate`, `asaur` and `MASS` through the Rdatasets collection [[24](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-rdatasets)], the education data from the UCI repository. The case studies of the thesis — student records of the University of Pannonia, hospital records, machine setups — are confidential; the public data sets were chosen so that every method meets the same kind of problem.

Table 1.2. Public data sets of the case studies.
| Data | Size | Used for |
|---|---|---|
| Rotterdam breast cancer [[25](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-royston2013rotterdam)] | 2982 patients | mixtures of local models (section [3.6](https://complexsystemsintelligence.github.io/survml/book/03-mixtures-of-local-survival-models.html#sec:mix:rotterdam)), stacking (section [7.3](https://complexsystemsintelligence.github.io/survml/book/07-beyond-the-classical-toolbox.html#sec:beyond:stacking)) |
| Veterans’ lung cancer trial [[10](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-kalbfleisch2002)] | 137 patients | Kaplan–Meier and log-rank, RMST |
| Malignant melanoma [[12](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-andersen1993)] | 205 patients | mixture cure model |
| MGUS [[26](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-kyle2002)] | 1384 patients | competing risks, Fine–Gray, pseudo-observations |
| EBMT transplantation [[27](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-dewreede2011)] | 2279 patients | sequential patterns of pathways (section [5.6](https://complexsystemsintelligence.github.io/survml/book/05-sequential-patterns-with-time-dependent.html#sec:seq:ebmt)) |
| PBC sequential visits [[28](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-murtaugh1994)] | 312 patients | itemsets per year, sequential rules |
| Glass capacitor life test [[29](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-meeker1998)] | 64 units | root causes of durations |
| OULAD [[30](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-kuzilek2017)] | 32 593 registrations | periods of assessments, conformal bounds |

## 1.5 A first analysis

The following lines load the EBMT data, mine the frequent pathways of complications after stem cell transplantation and turn the confidence of the continuation “recovery $\to$ relapse” into a function of time with a bootstrap band — the method of chapter [5](https://complexsystemsintelligence.github.io/survml/book/05-sequential-patterns-with-time-dependent.html#ch:sequences) in one call.

```
log, end, patients = datasets.load_ebmt4()
model = sm.FrequentSequenceSurvival(min_support=0.03, max_len=4, terminal=["death"]).fit(log, end=end)
print(model.rules_[["sequence", "support", "confidence", "median_elapsed"]].head(10).round(3))
```

The table shows, for example, that 82 % of the patients with a relapse died afterwards, with a median delay of 92 days. Section [5.6](https://complexsystemsintelligence.github.io/survml/book/05-sequential-patterns-with-time-dependent.html#sec:seq:ebmt) continues the analysis.
