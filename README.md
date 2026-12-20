<p align="center"><img src="https://raw.githubusercontent.com/ComplexSystemsIntelligence/survml/main/docs/_static/banner.png" alt="survml: integrated survival analysis and machine learning in Python"></p>

# survml: integrated survival analysis and machine learning

[![tests](https://github.com/ComplexSystemsIntelligence/survml/actions/workflows/ci.yml/badge.svg)](https://github.com/ComplexSystemsIntelligence/survml/actions/workflows/ci.yml)
[![docs](https://img.shields.io/badge/docs-gallery%20%2B%20API-285780)](https://complexsystemsintelligence.github.io/survml)
[![book](https://img.shields.io/badge/book-web%20%C2%B7%20PDF-D55E00)](https://complexsystemsintelligence.github.io/survml/book/)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24851665.svg)](https://doi.org/10.5281/zenodo.24851665)
[![PyPI](https://img.shields.io/pypi/v/survml.svg)](https://pypi.org/project/survml/)
[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/ComplexSystemsIntelligence/survml/blob/main/notebooks/survml_tour.ipynb)
[![License: MIT](https://img.shields.io/badge/license-MIT-green.svg)](https://github.com/ComplexSystemsIntelligence/survml/blob/main/LICENSE)

Survival analysis says *how long* it takes until an event — a failure, a
dropout, a relapse, the end of a machine setup. On its own it says little
about *why* some subjects fail early: which groups behave differently, which
combinations of earlier events trigger the outcome, which pathway leads where
and how fast. **survml** integrates survival analysis with machine learning
to answer these questions, following the methodology of the Complex Systems
Intelligence group of the University of Pannonia
([www.abonyilab.com](https://www.abonyilab.com/ai-data-science/survival-analysis)),
and adds recent survival methods that have no Python implementation
elsewhere. The classical estimators come from a small weighted core and from
[lifelines](https://lifelines.readthedocs.io); scikit-learn classifiers plug
into the learning-based methods.

How does survml compare with other packages for survival analysis with machine learning? See [choosing a package](https://complexsystemsintelligence.github.io/survml/choosing.html).

| Module | Contents |
|---|---|
| `survml.core` | Kaplan–Meier (weights, delayed entry, Greenwood, log–log CI), Nelson–Aalen, Aalen–Johansen, log-rank tests with Fleming–Harrington weights, pairwise tests, bootstrap bands |
| `survml.mixture` | **cluster-weighted mixtures of local survival models**: Weibull (or exponential, log-normal, log-logistic) local models with Gaussian and categorical gates, EM with censoring in the likelihood (new), AIC/BIC, Takagi–Sugeno fuzzy rules, weighted Kaplan–Meier validation (Csalódi, Bagyura & Abonyi 2021; Csalódi, Birkner & Abonyi 2021) |
| `survml.itemsets` | **frequent itemsets of triggering events per period**, association rules to competing outcomes, cumulative incidence in the cause-specific and subdistribution forms, incidences of itemset patterns and predictions (Csalódi & Abonyi 2021) |
| `survml.sequences` | **frequent sequences and sequential rules with time-dependent confidences**, chained continuations, bootstrap bands, log-rank comparisons, predictions; a censoring-aware Aalen–Johansen confidence function (new) (Csalódi et al. 2024, KBS and MethodsX) |
| `survml.changeover` | **root causes of long durations**: Cox regression with factors, likelihood-ratio and Holm-adjusted tests, PH check with stratification, level durations (Ruppert, Csalódi & Abonyi 2021) |
| `survml.competing` | Fine–Gray proportional subdistribution hazards regression with robust standard errors |
| `survml.pseudo` | jackknife pseudo-observations and GEE regression for survival probabilities, RMST and cumulative incidences |
| `survml.restricted` | restricted mean survival time with variance, two-sample difference and ratio, restricted mean time lost |
| `survml.cure` | logistic–Weibull mixture cure model by EM, with observed-information standard errors |
| `survml.stacking` | survival stacking: any scikit-learn classifier as a discrete-time survival model |
| `survml.conformal` | conformal lower prediction bounds under Type I censoring, fixed (Candès, Lei & Ren 2023) and adaptive cut-offs (Gui, Hore, Ren & Barber 2024) |
| `survml.metrics` | Harrell's and Uno's concordance, IPCW Brier score and its integral, D-calibration |
| `survml.datasets` | verified loaders of public data: Rotterdam, veterans, melanoma, MGUS, SEER prostate, EBMT pathways, PBC visits, capacitor life test, Open University Learning Analytics |
| `survml.simulate`, `survml.viz` | simulators with known truth; plots in the house style |

Neither `lifelines` nor `scikit-survival` fits Fine–Gray models, pseudo-observation
regression, mixture cure models with covariates, survival stacking or
conformal survival bounds; the integrated pattern-mining methods were available
only as MATLAB code.

## Installation

```bash
pip install survml
pip install git+https://github.com/ComplexSystemsIntelligence/survml   # development version
```

Python ≥ 3.10; depends on numpy, scipy, pandas, matplotlib, scikit-learn and lifelines.

## Quick start

```python
import numpy as np, pandas as pd
import survml as sm
from survml import datasets, viz

# 1. local survival models of breast cancer patients, read as fuzzy rules
rot = datasets.load_rotterdam()
Xc = pd.DataFrame({"age": rot.age, "log_pgr": np.log1p(rot.pgr), "log_er": np.log1p(rot.er)})
Xd = pd.DataFrame({"grade": rot.grade.astype(str), "size": rot["size"], "chemo": rot.chemo.astype(str)})
mix = sm.ClusterWeightedSurvival(4, reg_covar=0.02, random_state=0).fit(rot.rfs_time / 365.25, rot.rfs_event, Xc, Xd)
for rule in mix.to_rules():
    print(rule)
viz.plot_mixture(mix)

# 2. time-dependent confidence of patient pathways after transplantation
log, end, patients = datasets.load_ebmt4()
seq = sm.FrequentSequenceSurvival(min_support=0.03, terminal=["death"]).fit(log, end=end)
print(seq.confidence_function(("recovery", "relapse"), grid=[100, 365, 1000], n_boot=100))

# 3. competing risks: Fine-Gray regression of progression in MGUS
mg = datasets.load_mgus2().dropna()
print(sm.FineGray(cause=1).fit(mg[["age", "male", "hgb", "creat", "mspike"]], mg.etime, mg.event).summary_)
```

The [gallery](https://complexsystemsintelligence.github.io/survml/auto_examples/index.html)
has one worked example per method on public data, and the
[book](https://complexsystemsintelligence.github.io/survml/book.html) explains the
theory behind every function.

## Citing

Please cite the software — R. Csalódi, J. Abonyi: *survml: integrated survival analysis
and machine learning in Python*, 2026, [doi:10.5281/zenodo.24851665](https://doi.org/10.5281/zenodo.24851665)
(`CITATION.cff`) — together with the original
publications of the methods you use:

* R. Csalódi, Z. Bagyura, J. Abonyi: Mixture of survival analysis models — cluster-weighted Weibull distributions. *IEEE Access* 9 (2021) 152288–152299. [doi:10.1109/ACCESS.2021.3127576](https://doi.org/10.1109/ACCESS.2021.3127576)
* R. Csalódi, Z. Birkner, J. Abonyi: Learning interpretable mixture of Weibull distributions. *Data* 6 (2021) 125. [doi:10.3390/data6120125](https://doi.org/10.3390/data6120125)
* R. Csalódi, J. Abonyi: Integrated survival analysis and frequent pattern mining for course failure-based prediction of student dropout. *Mathematics* 9 (2021) 463. [doi:10.3390/math9050463](https://doi.org/10.3390/math9050463)
* R. Csalódi, Z. Bagyura, Á. Vathy-Fogarassy, J. Abonyi: Time-dependent frequent sequence mining-based survival analysis. *Knowledge-Based Systems* (2024) 111885. [doi:10.1016/j.knosys.2024.111885](https://doi.org/10.1016/j.knosys.2024.111885)
* R. Csalódi, Z. Bagyura, J. Abonyi: Time-dependent sequential association rule-based survival analysis: a healthcare application. *MethodsX* (2024) 102535. [doi:10.1016/j.mex.2023.102535](https://doi.org/10.1016/j.mex.2023.102535)
* T. Ruppert, R. Csalódi, J. Abonyi: Estimation of machine setup and changeover times by survival analysis. *Computers & Industrial Engineering* 153 (2021) 107026. [doi:10.1016/j.cie.2020.107026](https://doi.org/10.1016/j.cie.2020.107026)
* R. Csalódi: *Machine learning supported survival analysis*. PhD thesis, University of Pannonia (2024). [doi:10.18136/PE.2024.893](https://doi.org/10.18136/PE.2024.893)

## License

Code: MIT. Book (`book/`): CC BY 4.0. The research was supported by the
National Research, Development and Innovation Office of Hungary (NKFIH)
through the OTKA 143482 project.
