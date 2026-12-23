# 7 Beyond the classical toolbox

> This chapter collects four recent methods that complete the integrated analyses of the previous chapters and that have no implementation in the established Python packages.

Source: https://complexsystemsintelligence.github.io/survml/book/07-beyond-the-classical-toolbox.html

# 7 Beyond the classical toolbox

This chapter collects four recent methods that complete the integrated analyses of the previous chapters and that have no implementation in the established Python packages. The restricted mean survival time summarizes a comparison when hazards are not proportional; mixture cure models separate whether an event happens from when; survival stacking turns any classifier into a survival model; conformal inference wraps any survival model into lower prediction bounds with a coverage guarantee. The chapter closes with the measures that evaluate survival predictions.

## 7.1 Restricted mean survival time

A hazard ratio summarizes a comparison by one number only when the hazards are proportional. When the curves cross, as in the veterans’ trial of figure [2.3](https://complexsystemsintelligence.github.io/survml/book/02-classical-building-blocks.html#fig:found:km), it averages effects of opposite sign. The restricted mean survival time, $$
\tag{7.1}
\mathrm{RMST}(\tau)=\int_0^\tau S(u)\,du=E[\min(T,\tau)],
$$

the mean event-free time within a horizon $\tau$, needs no such assumption and is read in time units [[17](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-royston2013rmst), [51](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-uno2014)]. Its Kaplan–Meier estimate is the area under the curve, and its variance $$
\tag{7.2}
\widehat{\operatorname{Var}}\,\widehat{\mathrm{RMST}}(\tau)=\sum_{t_f\le\tau}\Bigl[\int_{t_f}^{\tau}\hat S(u)\,du\Bigr]^2\frac{m_f}{N_f(N_f-m_f)}
$$

follows from Greenwood’s formula; the test suite checks it against the bootstrap. `rmst_test` compares two groups by the difference and the ratio of their restricted means with Wald intervals; `PseudoRegression("rmst", tau=...)` adjusts the comparison for covariates (section [6.3](https://complexsystemsintelligence.github.io/survml/book/06-competing-risks-regression.html#sec:comp:pseudo)).

```
vet = datasets.load_veteran()
for tau in (90, 180, 365):
    print(sm.rmst_test(vet["time"], vet["status"], vet["treatment"], tau))
reg = sm.PseudoRegression("rmst", tau=365).fit(
    vet[["karno", "age"]].assign(test=(vet["treatment"] == "test").astype(int)), vet["time"], vet["status"])
print(reg.summary_.round(2))
```

In the veterans’ trial the test arm lived 6.3 days less within 90 days, 13.8 days less within 180 days and 6.6 days less within a year than the standard arm (one-year RMST 112 against 119 days, 95 % CI of the difference $-45$ to 32 days, $p=0.74$). Adjusted for the Karnofsky performance score and age, the effect of the test treatment on the one-year restricted mean is $-2.9$ days (SE 17.8), while every 10 points of the performance score add 26 days (figure [7.1](https://complexsystemsintelligence.github.io/survml/book/07-beyond-the-classical-toolbox.html#fig:beyond:rmst)).

![Figure 7.1. Kaplan–Meier curves of the veterans’ trial; the shaded areas up to the dotted line are the restricted mean survival times within one year.](https://complexsystemsintelligence.github.io/survml/book/figures/06_beyond/plot_01_rmst_1.svg)Figure 7.1. Kaplan–Meier curves of the veterans’ trial; the shaded areas up to the dotted line are the restricted mean survival times within one year.

[Open in Colab](https://colab.research.google.com/github/ComplexSystemsIntelligence/survml/blob/gh-pages/notebooks/auto_examples/06_beyond/plot_01_rmst.ipynb)[Example `plot_01_rmst.py` in the gallery](https://complexsystemsintelligence.github.io/survml/auto_examples/06_beyond/plot_01_rmst.html)

## 7.2 Mixture cure models

When the follow-up is long enough and the Kaplan–Meier curve levels off above zero, part of the population will never experience the event: cured patients, loyal customers, products that never fail. The mixture cure model [[52](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-boag1949), [53](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-farewell1982)] writes the population survival as $$
\tag{7.3}
S(t\mid\mathbf{z},\mathbf{x})=1-\pi(\mathbf{z})+\pi(\mathbf{z})\,S_u(t\mid\mathbf{x}),\qquad \pi(\mathbf{z})=\frac{1}{1+e^{-\mathbf{z}^{\mathsf{T}}\boldsymbol{\gamma}}},
$$

where the *incidence*$\pi(\mathbf{z})$ is the probability of being susceptible and the *latency*$S_u$ the survival of the susceptible subjects, here a Weibull proportional hazards model $S_u(t\mid\mathbf{x})=\exp[-(t/\theta)^\beta e^{\mathbf{x}^{\mathsf{T}}\boldsymbol{\eta}}]$ [[54](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-peng2000), [55](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-sy2000), [18](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-amico2018)]. The covariates of the two parts may differ: a factor can make the event more likely without making it come sooner. The model is a two-component mixture in the sense of chapter [3](https://complexsystemsintelligence.github.io/survml/book/03-mixtures-of-local-survival-models.html#ch:mixture), one component with an infinite survival time, and is estimated by the same EM logic. The E-step gives the posterior probability of susceptibility, which is one for an event and $$
\tag{7.4}
w_i=\frac{\pi_i S_u(t_i)}{1-\pi_i+\pi_i S_u(t_i)}
$$

for a censored subject; the M-step fits a logistic regression with the fractional responses $w_i$ and a weighted censored Weibull regression. Standard errors come from the observed information of the marginal likelihood. On simulated data (`simulate.make_cure`) the estimates recover the true incidence and latency parameters within 0.15.

```
mel = datasets.load_melanoma()
cure = sm.MixtureCure().fit(mel["years"], mel["event"], Z=mel[["thickness", "ulcer", "sex"]],
                            X=mel[["thickness", "ulcer"]])
print(cure.summary_.round(3))
print(f"estimated cure fraction: {cure.cure_fraction_:.1%}")
ax = viz.plot_cure(cure, mel["years"], mel["event"])
ax.set_xlabel("years after surgery")
```

Of 205 melanoma patients operated in Odense [[12](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-andersen1993)], 57 died of melanoma during up to 15 years. The cure model estimates that 63 % of the patients are cured (figure [7.2](https://complexsystemsintelligence.github.io/survml/book/07-beyond-the-classical-toolbox.html#fig:beyond:cure)). Ulceration of the tumour multiplies the odds of susceptibility by 3.4 and, among the susceptible, the hazard by 1.7; tumour thickness acts on both parts (odds ratio 1.10 and hazard ratio 1.12 per mm); men are more likely to be susceptible (odds ratio 1.7).

![Figure 7.2. Kaplan–Meier estimate of melanoma-specific survival and the population survival of the logistic–Weibull mixture cure model; the dashed line is the e](https://complexsystemsintelligence.github.io/survml/book/figures/06_beyond/plot_02_cure_1.svg)Figure 7.2. Kaplan–Meier estimate of melanoma-specific survival and the population survival of the logistic–Weibull mixture cure model; the dashed line is the estimated cure fraction.

[Open in Colab](https://colab.research.google.com/github/ComplexSystemsIntelligence/survml/blob/gh-pages/notebooks/auto_examples/06_beyond/plot_02_cure.ipynb)[Example `plot_02_cure.py` in the gallery](https://complexsystemsintelligence.github.io/survml/auto_examples/06_beyond/plot_02_cure.html)

## 7.3 Survival stacking

Survival stacking [[19](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-craig2025), [56](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-craig2021arxiv)] casts a censored survival problem as binary classification (figure [7.3](https://complexsystemsintelligence.github.io/survml/book/07-beyond-the-classical-toolbox.html#fig:beyond:stacking)). For every period $(c_{k-1},c_k]$ — every distinct event time, or quantile intervals of the event times in large samples — the subjects at risk form a block of rows with their covariates and an encoding of the period; the response is 1 for the subjects who fail in the period and 0 for the others. A classifier fitted to the stacked data estimates the discrete hazard, and $$
\tag{7.5}
\hat h(c_k\mid\mathbf{x})=\hat P(y=1\mid\mathbf{x},k),\qquad \hat S(c_k\mid\mathbf{x})=\prod_{l\le k}\bigl[1-\hat h(c_l\mid\mathbf{x})\bigr].
$$

With a one-hot encoding of the periods and logistic regression the time coefficients play the role of the baseline hazard and the model approximates the Cox model; Craig, Zhong and Tibshirani show that the logistic likelihood reduces to the partial likelihood up to a constant when the risk sets are large [[19](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-craig2025)]. With gradient boosting or random forests it becomes a non-linear survival model that keeps the classifier’s tools for tuning and interpretation; with coarse periods it is the discrete-time hazard model [[57](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-tutz2016)].

![Figure 7.3. Survival stacking. Every period contributes the subjects at risk in it, with their covariates, the period and the indicator of failing in it. Subjec](https://complexsystemsintelligence.github.io/survml/book/pics/07_beyond-tikz-1.svg)Figure 7.3. Survival stacking. Every period contributes the subjects at risk in it, with their covariates, the period and the indicator of failing in it. Subject 2, censored in period 2, appears in periods 1 and 2 with $y=0$. A classifier fitted to the stacked rows estimates the discrete hazard.

```
rot = datasets.load_rotterdam()
t = rot["rfs_time"].to_numpy() / 365.25
e = rot["rfs_event"].to_numpy()
X = pd.DataFrame({"age": rot["age"], "size": rot["size_mm"], "nodes": np.log1p(rot["nodes"]),
                  "pgr": np.log1p(rot["pgr"]), "er": np.log1p(rot["er"]), "grade": rot["grade"],
                  "hormon": rot["hormon"], "chemo": rot["chemo"], "meno": rot["meno"]})
idx = np.random.default_rng(0).permutation(len(t))
tr, te = idx[:2000], idx[2000:]
grid = np.linspace(1, 10, 19)
models = {"logistic (≈ Cox)": sm.SurvivalStacking(n_bins=30),
          "gradient boosting": sm.SurvivalStacking(HistGradientBoostingClassifier(
              max_iter=200, learning_rate=0.05, max_leaf_nodes=15), n_bins=30)}
scores = {}
for name, m in models.items():
    m.fit(X.iloc[tr], t[tr], e[tr])
    S = m.predict_survival_function(X.iloc[te], grid)
    risk = m.predict_risk(X.iloc[te], 10)
    scores[name] = sm.brier_score(t[te], e[te], S, grid, t[tr], e[tr])
    print(f"{name:20s} C={sm.concordance_index(t[te], e[te], risk):.3f} "
          f"Uno C={sm.uno_concordance(t[te], e[te], risk, 10, t[tr], e[tr]):.3f} "
          f"IBS={sm.integrated_brier_score(t[te], e[te], S, grid, time_train=t[tr], event_train=e[tr]):.4f}")
km = sm.KaplanMeier().fit(t[tr], e[tr])
scores["Kaplan–Meier (no covariates)"] = sm.brier_score(t[te], e[te], np.tile(km.predict(grid), (len(te), 1)),
                                                        grid, t[tr], e[tr])
ax = viz.plot_brier(grid, scores)
ax.set_xlabel("years")
```

On the Rotterdam patients (2000 for training, 982 for testing) the stacked logistic regression reaches a Harrell concordance of 0.676, Uno’s concordance 0.663 and an integrated Brier score of 0.192 over one to ten years; gradient boosting does not improve on it (0.666, 0.661, 0.194), a reminder that the relations in this cohort are close to log-linear. Both are far better than the Kaplan–Meier curve without covariates (figure [7.4](https://complexsystemsintelligence.github.io/survml/book/07-beyond-the-classical-toolbox.html#fig:beyond:brier)).

![Figure 7.4. IPCW Brier scores on 982 held-out Rotterdam patients of survival stacking with logistic regression and gradient boosting, and of the Kaplan–Meier cu](https://complexsystemsintelligence.github.io/survml/book/figures/06_beyond/plot_03_stacking_1.svg)Figure 7.4. IPCW Brier scores on 982 held-out Rotterdam patients of survival stacking with logistic regression and gradient boosting, and of the Kaplan–Meier curve without covariates.

[Open in Colab](https://colab.research.google.com/github/ComplexSystemsIntelligence/survml/blob/gh-pages/notebooks/auto_examples/06_beyond/plot_03_stacking.ipynb)[Example `plot_03_stacking.py` in the gallery](https://complexsystemsintelligence.github.io/survml/auto_examples/06_beyond/plot_03_stacking.html)

## 7.4 Conformal lower prediction bounds

A survival curve is a distribution; a decision often needs one number with a guarantee: a time $\hat L(\mathbf{x})$ that the subject will survive with probability at least $1-\alpha$. Conformal inference [[58](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-vovk2005)] provides such guarantees for any model, and Candès, Lei and Ren [[20](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-candes2023)] extended it to censored survival times. The setting is *Type I censoring*: the censoring time $C$ of every subject is known in advance — the end of a study, of a course, of a contract — also for those who had the event.

##### 7.4.0.0.1 Fixed cut-off.

The data are split into a training and a calibration part. For a cut-off $c_0$, a calibration subject with $C_i\ge c_0$ has an observed $T_i\wedge c_0$; the conformity score of the distributional method is $V_i=\alpha-\hat F(T_i\wedge c_0\mid\mathbf{x}_i)$, where $\hat F$ is the survival model fitted on the training part. Because the calibration subjects with $C\ge c_0$ are a selected sample, their scores get the weights $w(\mathbf{x})=1/\hat P(C\ge c_0\mid\mathbf{x})$ from a model of the censoring times, and the threshold $\eta(\mathbf{x})$ is the $(1-\alpha)$ quantile of the weighted score distribution with an extra mass at $+\infty$ for the test point. The bound is $$
\tag{7.6}
\hat L(\mathbf{x})=\hat F^{-1}\bigl(\alpha-\eta(\mathbf{x})\mid\mathbf{x}\bigr)\wedge c_0 .
$$

It is valid in finite samples when censoring is independent of $(T,\mathbf{x})$, and *doubly robust* otherwise: approximately valid if either the censoring model or the survival model is accurate [[20](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-candes2023)]. The cut-off trades bias for information; `survml` chooses it on a hold-out part of the training data.

##### 7.4.0.0.2 Adaptive cut-offs.

Gui, Hore, Ren and Barber [[21](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-gui2024)] avoid the single cut-off. They calibrate a whole family of candidate bounds, the model quantiles capped by a high quantile of the censoring time, $\hat f_a(\mathbf{x})=\min\{\hat q_a(\mathbf{x}),\hat q^C_{1-\beta}(\mathbf{x})\}$, by the weighted miscoverage estimate $$
\tag{7.7}
\hat\alpha(a)=\frac{\sum_i\hat w_a(\mathbf{x}_i)\,\mathbb 1\{T_i<\hat f_a(\mathbf{x}_i)\le C_i\}}{\sum_i\hat w_a(\mathbf{x}_i)\,\mathbb 1\{\hat f_a(\mathbf{x}_i)\le C_i\}},
$$

choose the largest level $\hat a$ whose running maximum $\sup_{a'\le a}\hat\alpha(a')$ stays below $\alpha$, and return $\hat L(\mathbf{x})=\hat f_{\hat a}(\mathbf{x})$. The guarantee is again doubly robust and asymptotic; with accurate quantiles the bounds are also approximately conditionally valid.

`ConformalSurvival` accepts any survival model with `fit` and `predict_survival_function` (survival stacking by default) and estimates $P(C\ge c\mid\mathbf{x})$ by distribution regression — a classifier per quantile of $C$. In ten simulated replicates with covariate-dependent censoring (`simulate.make_type1_censored`, 2000 training and 3000 test subjects, $\alpha=0.1$) the adaptive bounds covered 90.1 % of the true times on average (range 88.2–91.6 %), the fixed-cut-off bounds 89.8 % (87.3–91.4 %).

```
w = datasets.oulad_withdrawal("BBB")
# the presentation fixes the end of the module (the censoring time), so it enters the covariates
X = w[["score_first", "credits", "prev_attempts", "imd", "female", "higher_ed"]].join(
    pd.get_dummies(w["code_presentation"], prefix="pres", drop_first=True).astype(float))
rng = np.random.default_rng(0)
test = rng.uniform(size=len(w)) < 0.3
fits = {}
for method in ("adaptive", "fixed"):
    cs = sm.ConformalSurvival(alpha=0.1, method=method, random_state=1)
    cs.fit(X[~test], w["time"][~test], w["event"][~test], w["censor_time"][~test])
    L = cs.predict(X[test])
    t, e, C = (w[c][test].to_numpy() for c in ("time", "event", "censor_time"))
    miss = (e == 1) & (t < L)          # withdrew before the bound
    unknown = (e == 0) & (C < L)       # still registered at the end, which comes before the bound
    print(f"{method:9s} coverage between {1 - np.mean(miss | unknown):.3f} and {1 - np.mean(miss):.3f}, "
          f"median bound {np.median(L):.0f} days")
    fits[method] = (cs, L)
```

In module BBB of the Open University (section [4.6](https://complexsystemsintelligence.github.io/survml/book/04-frequent-itemsets-and-competing-risks.html#sec:items:oulad)) every student is censored at the end of the presentation, a date fixed in advance and determined by the presentation, which therefore enters the covariates. The fixed-cut-off bounds cover 92.8 % of the test students, with a median bound of 47 days. The adaptive bounds are much longer (median 135 days), but on this data set their coverage among the students who withdrew is only 88.1 %, below the target; the miscoverage estimate (7.7) (figure [7.5](https://complexsystemsintelligence.github.io/survml/book/07-beyond-the-classical-toolbox.html#fig:beyond:alphahat)) is noisy at the chosen level, and neither the stacked logistic model nor the censoring model is accurate enough for the double robustness to hold. The comparison is instructive: the adaptive method is more efficient, the fixed one more robust, and checking the coverage on held-out data is part of the method.

![Figure 7.5. Weighted miscoverage estimate \(\hat\alpha(a)\) of the adaptive conformal method on the calibration students and the chosen level \(\hat a\) .](https://complexsystemsintelligence.github.io/survml/book/figures/06_beyond/plot_04_conformal_1.svg)Figure 7.5. Weighted miscoverage estimate $\hat\alpha(a)$ of the adaptive conformal method on the calibration students and the chosen level $\hat a$.

[Open in Colab](https://colab.research.google.com/github/ComplexSystemsIntelligence/survml/blob/gh-pages/notebooks/auto_examples/06_beyond/plot_04_conformal.ipynb)[Example `plot_04_conformal.py` in the gallery](https://complexsystemsintelligence.github.io/survml/auto_examples/06_beyond/plot_04_conformal.html)

![Figure 7.6. Adaptive lower prediction bounds against the observed times of the test students. Red: withdrew before the bound; gray: still registered at the end ](https://complexsystemsintelligence.github.io/survml/book/figures/06_beyond/plot_04_conformal_2.svg)Figure 7.6. Adaptive lower prediction bounds against the observed times of the test students. Red: withdrew before the bound; gray: still registered at the end of the module, which came before the bound.

## 7.5 Evaluating survival predictions

Survival predictions are evaluated by discrimination and calibration. Harrell’s concordance index [[59](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-harrell1982)] is the share of comparable pairs — the shorter time is an event — that a risk score orders correctly; Uno’s concordance [[60](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-uno2011)] weights the pairs by the inverse probability of censoring so that it does not depend on the censoring distribution. The Brier score at time $t$ is the mean squared difference between the predicted survival probability and the observed status, with inverse-probability-of-censoring weights [[61](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-graf1999)]; its integral over a range of times summarizes a whole curve. D-calibration [[62](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-haider2020)] checks that the predicted survival probabilities at the observed times are uniformly distributed, as they are for calibrated individual curves, and tests it by $\chi^2$. The implementations of `survml.metrics` agree with `scikit-survival` in the test suite.

In a nutshell — Beyond the classical toolbox

The restricted mean survival time compares groups in time units without proportional hazards. Mixture cure models separate the probability of the event from its timing by a logistic and a Weibull part fitted by EM. Survival stacking lets any classifier learn a discrete hazard. Conformal inference turns any survival model into lower bounds with a guaranteed coverage under Type I censoring, with a fixed or adaptive cut-off. Concordance, Brier score and D-calibration evaluate predictions.
