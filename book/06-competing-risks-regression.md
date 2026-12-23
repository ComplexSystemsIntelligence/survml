# 6 Competing-risks regression

> Chapter 4 estimated cumulative incidences for segments defined by patterns of events. This chapter regresses them on covariates.

Source: https://complexsystemsintelligence.github.io/survml/book/06-competing-risks-regression.html

# 6 Competing-risks regression

Chapter [4](https://complexsystemsintelligence.github.io/survml/book/04-frequent-itemsets-and-competing-risks.html#ch:itemsets) estimated cumulative incidences for segments defined by patterns of events. This chapter regresses them on covariates. It presents the Fine–Gray proportional subdistribution hazards model with its inverse-probability-of-censoring weights and robust variance, regression on jackknife pseudo-observations as a flexible alternative, and the restricted mean time lost, which splits the time lost before a horizon by cause. The case study is progression to a plasma cell malignancy in monoclonal gammopathy, where death from other causes competes.

## 6.1 Two hazards, two regressions

With competing risks a regression model can target either hazard of section [2.5](https://complexsystemsintelligence.github.io/survml/book/02-classical-building-blocks.html#sec:found:competing). A Cox model of the cause-specific hazard (2.7), fitted by censoring the competing events, describes the *rate* of the event among those still free of any event; it is the right model for aetiology, but its coefficients do not translate into the cumulative incidence, which also depends on the hazards of the other causes [[33](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-putter2007)]. A covariate can raise the cause-specific hazard of progression and still lower the probability of progression, if it raises the hazard of death even more. For prediction — what is the probability that *this* patient progresses within ten years? — the cumulative incidence itself must be modelled.

## 6.2 The Fine–Gray model

Fine and Gray [[14](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-fine1999)] model the subdistribution hazard (2.8) of cause $c$ proportionally, $$
\tag{6.1}
\lambda_c(t\mid\mathbf{z})=\lambda_{c,0}(t)\exp(\mathbf{z}^{\mathsf{T}}\boldsymbol{\beta}),\qquad
F_c(t\mid\mathbf{z})=1-\exp\bigl[-\Lambda_{c,0}(t)\,e^{\mathbf{z}^{\mathsf{T}}\boldsymbol{\beta}}\bigr],
$$

so that $\exp(\beta_k)$, the subdistribution hazard ratio, acts monotonically on the cumulative incidence. The risk set of the subdistribution hazard contains the subjects still free of any event and, with weights, those who failed from a competing cause before $t$. Because the latter would have been censored at some point, their weight at time $u$ is the probability that they would still be under observation, $$
\tag{6.2}
w_i(u)=\frac{\hat G(u-)}{\hat G(\min(u,T_i)-)},
$$

with $\hat G$ the Kaplan–Meier estimate of the censoring distribution. The coefficients maximize the weighted partial likelihood $$
\tag{6.3}
\ell(\boldsymbol{\beta})=\sum_{i:\,\delta_i=c}\Bigl[\mathbf{z}_i^{\mathsf{T}}\boldsymbol{\beta}-\log\sum_{j}w_j(t_i)\,e^{\mathbf{z}_j^{\mathsf{T}}\boldsymbol{\beta}}\Bigr],
$$

which `survml` solves by Newton–Raphson with step halving; the baseline cumulative subdistribution hazard is the weighted Breslow estimator $\hat\Lambda_{c,0}(t)=\sum_{t_i\le t,\delta_i=c}1/\sum_j w_j(t_i)e^{\mathbf{z}_j^{\mathsf{T}}\hat{\boldsymbol{\beta}}}$. The robust (sandwich) variance uses the score residuals of (6.3); it treats $\hat G$ as known and omits a term of the exact variance of Fine and Gray that is usually small. A simulation from the Fine–Gray design (`simulate.make_competing_risks`) with 150 replicates of 600 subjects (seeds 1000–1149) gives mean estimates of 0.500 and $-0.504$ for true values of 0.5 and $-0.5$, and the mean robust standard errors (0.075, 0.076) match the empirical standard deviations of the estimates (0.070, 0.080). Without covariates the model reproduces the Aalen–Johansen estimator.

## 6.3 Pseudo-observations

Every quantity that the Kaplan–Meier or Aalen–Johansen estimator can estimate for the whole sample — a survival probability, a restricted mean, a cumulative incidence — can become a regression target through pseudo-observations [[15](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-andersen2003), [16](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-andersen2010)]. With $\hat\theta$ the estimate from all $N$ subjects and $\hat\theta_{-i}$ the estimate without subject $i$, the jackknife pseudo-observation $$
\tag{6.4}
\hat\theta_i=N\hat\theta-(N-1)\hat\theta_{-i}
$$

behaves like an uncensored observation of $\theta$ for subject $i$: its expectation given the covariates is approximately $\theta(\mathbf{z}_i)$. A generalized linear model $g\{E[\hat\theta_i]\}=\mathbf{z}_i^{\mathsf{T}}\boldsymbol{\beta}$ fitted by estimating equations, with the sandwich variance clustered on the subjects, completes the method. The link chooses the model: the complementary log–log link for a cumulative incidence, $F=1-\exp(-e^{\eta})$, is a proportional subdistribution hazards model like (6.1), but at a finite set of times; the identity or log link for the restricted mean gives differences or ratios of mean event-free time (section [7.1](https://complexsystemsintelligence.github.io/survml/book/07-beyond-the-classical-toolbox.html#sec:beyond:rmst)). With several evaluation times every time gets its own intercept. `survml` computes the leave-one-out Kaplan–Meier curves of all subjects at once in closed form, by removing each subject from the risk sets it belongs to; for the Aalen–Johansen estimator it refits.

## 6.4 Restricted mean time lost

Integrating the cumulative incidence up to a horizon $\tau$ gives the restricted mean time lost to cause $c$, $\mathrm{RMTL}_c(\tau)=\int_0^\tau F_c(u)\,du$ [[50](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-andersen2013rmtl)]. The restricted mean survival time and the times lost to the causes add up to the horizon, $\mathrm{RMST}(\tau)+\sum_c\mathrm{RMTL}_c(\tau)=\tau$, so the time lost is split by cause in the natural unit of time.

In a nutshell — Competing-risks regression

The Fine–Gray model regresses the cumulative incidence through a proportional subdistribution hazard; the subjects of competing events stay in the risk set with inverse-probability-of-censoring weights, and the robust variance comes from score residuals. Pseudo-observations turn survival probabilities, restricted means and cumulative incidences at chosen times into outcomes of an ordinary GLM. The restricted mean time lost splits the time lost before a horizon by cause.

## 6.5 Progression in monoclonal gammopathy

Patients with monoclonal gammopathy of undetermined significance (MGUS) are at risk of progressing to a plasma cell malignancy, but most of them die of other causes first [[26](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-kyle2002)]. Of the 1338 patients of the Mayo Clinic cohort with complete covariates, 112 progressed and 838 died without progression (figure [2.2](https://complexsystemsintelligence.github.io/survml/book/02-classical-building-blocks.html#fig:found:aj)).

```
mg = datasets.load_mgus2().dropna(subset=["hgb", "creat", "mspike"])
X = mg[["age", "male", "hgb", "creat", "mspike"]]
fg = sm.FineGray(cause=1).fit(X, mg["etime"], mg["event"])
print(fg.summary_.round(3))
ax = viz.plot_forest(fg.summary_, "shr", "shr lower", "shr upper", xlabel="subdistribution hazard ratio")
```

The size of the M-spike is the only strong predictor of progression: each g/dl multiplies the subdistribution hazard by 2.48 (95 % CI 1.82–3.37). Age *lowers* the cumulative incidence of progression (0.982 per year), not because old age protects from malignancy but because older patients die of other causes first — a typical competing-risks effect that a cause-specific model would not show (figure [6.1](https://complexsystemsintelligence.github.io/survml/book/06-competing-risks-regression.html#fig:comp:fg)). Sex, haemoglobin and creatinine have no significant effect.

![Figure 6.1. Subdistribution hazard ratios of progression to a plasma cell malignancy in 1338 MGUS patients (Fine–Gray model, robust 95 % confidence intervals).](https://complexsystemsintelligence.github.io/survml/book/figures/05_competing/plot_01_mgus_fine_gray_1.svg)Figure 6.1. Subdistribution hazard ratios of progression to a plasma cell malignancy in 1338 MGUS patients (Fine–Gray model, robust 95 % confidence intervals).

[Open in Colab](https://colab.research.google.com/github/ComplexSystemsIntelligence/survml/blob/gh-pages/notebooks/auto_examples/05_competing/plot_01_mgus_fine_gray.ipynb)[Example `plot_01_mgus_fine_gray.py` in the gallery](https://complexsystemsintelligence.github.io/survml/auto_examples/05_competing/plot_01_mgus_fine_gray.html)

```
po = sm.PseudoRegression("cif", times=[60, 120, 240], cause=1, link="cloglog").fit(X, mg["etime"], mg["event"])
print(po.summary_.round(3))
```

Regression on the pseudo-observations of the cumulative incidence at 5, 10 and 20 years with the complementary log–log link confirms the result with a different estimator: the M-spike coefficient is 1.02 (SE 0.24) against 0.91 (0.16) in the Fine–Gray model, the other coefficients are not significant. The time-specific intercepts trace the baseline incidence. Figure [6.2](https://complexsystemsintelligence.github.io/survml/book/06-competing-risks-regression.html#fig:comp:cif) shows the predicted cumulative incidence of progression for a typical patient with an M-spike of 0.5 and 2.0 g/dl.

![Figure 6.2. Predicted cumulative incidence of progression for a patient with median covariates and an M-spike of 0.5 or 2.0 g/dl (Fine–Gray model).](https://complexsystemsintelligence.github.io/survml/book/figures/05_competing/plot_01_mgus_fine_gray_2.svg)Figure 6.2. Predicted cumulative incidence of progression for a patient with median covariates and an M-spike of 0.5 or 2.0 g/dl (Fine–Gray model).
