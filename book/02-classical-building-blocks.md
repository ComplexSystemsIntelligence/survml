# 2 Classical building blocks

> Every integrated method of the book ends in one of a few classical estimators. This chapter introduces them in the form in which survml uses them: the functions that describe a survival time, censoring and risk sets, the…

Source: https://complexsystemsintelligence.github.io/survml/book/02-classical-building-blocks.html

# 2 Classical building blocks

Every integrated method of the book ends in one of a few classical estimators. This chapter introduces them in the form in which `survml` uses them: the functions that describe a survival time, censoring and risk sets, the Kaplan–Meier and Nelson–Aalen estimators with case weights, maximum likelihood for parametric models, competing risks with the cause-specific and the subdistribution view and the Aalen–Johansen estimator, the log-rank test, the Cox model and the bootstrap. Two public cohorts illustrate them.

## 2.1 Functions of a survival time

A non-negative random variable $T$ — the time until an event — is described equivalently by five functions (figure [2.1](https://complexsystemsintelligence.github.io/survml/book/02-classical-building-blocks.html#fig:found:functions)). The survival function $S(t)=P(T>t)$ is the probability that the event has not happened by $t$; the distribution function is $F(t)=1-S(t)$ and the density $f(t)=F'(t)$. The hazard $$
\tag{2.1}
h(t)=\lim_{\Delta t\to0}\frac{P(t\le T<t+\Delta t\mid T\ge t)}{\Delta t}=\frac{f(t)}{S(t)}
$$

is the instantaneous rate of the event among those still at risk, and the cumulative hazard $\Lambda(t)=\int_0^t h(u)\,du$ gives back the survival function as $S(t)=\exp[-\Lambda(t)]$. The Weibull distribution, the workhorse of reliability and of chapter [3](https://complexsystemsintelligence.github.io/survml/book/03-mixtures-of-local-survival-models.html#ch:mixture), has $$
\tag{2.2}
S(t)=\exp\bigl[-(t/\theta)^{\beta}\bigr],\qquad h(t)=\frac{\beta}{\theta}\Bigl(\frac{t}{\theta}\Bigr)^{\beta-1},
$$

with scale $\theta$ and shape $\beta$: a decreasing hazard for $\beta<1$ (infant mortality, early dropout), a constant one for $\beta=1$ (the exponential distribution), an increasing one for $\beta>1$ (wear-out).

![Figure 2.1. The functions that describe a survival time and their relations (blue) with the estimators that target them (red). Any one of them determines the ot](https://complexsystemsintelligence.github.io/survml/book/pics/02_foundations-tikz-1.svg)Figure 2.1. The functions that describe a survival time and their relations (blue) with the estimators that target them (red). Any one of them determines the others; the Kaplan–Meier estimator targets the survival function, the Nelson–Aalen estimator the cumulative hazard, parametric maximum likelihood all of them at once.

## 2.2 Censoring and risk sets

The sample consists of pairs $(t_n,\delta_n)$, $n=1,\dots,N$, where $t_n=\min(T_n,C_n)$ is the observed time, $C_n$ the censoring time and $\delta_n=\mathbb 1\{T_n\le C_n\}$ the event indicator. All estimators of this chapter assume *independent censoring*: given the covariates, the censoring time carries no information on the event time. Let $t_1<t_2<\dots$ be the distinct observed times; the *risk set* at $t_f$ contains the subjects still under observation, $N_f=\left\lvert \{n:t_n\ge t_f\} \right\rvert$, and $m_f$ of them have the event at $t_f$. Censored subjects contribute to the risk sets until their censoring time and then leave without an event.

Two variants of the risk set appear later. With *delayed entry* (left truncation) a subject enters the risk set only at its entry time $e_n$, $N_f=\left\lvert \{n:e_n<t_f\le t_n\} \right\rvert$; `survml` supports it in every non-parametric estimator. With *case weights*$w_n\ge0$ the counts become sums of weights, $N_f=\sum_{n:t_n\ge t_f}w_n$ and $m_f=\sum_{n:t_n=t_f,\delta_n=1}w_n$. Weights are what the integrated methods need: the membership of a subject in a cluster (chapter [3](https://complexsystemsintelligence.github.io/survml/book/03-mixtures-of-local-survival-models.html#ch:mixture)), the multiplicity of a subject in a bootstrap sample, the inverse probability of being uncensored (chapter [6](https://complexsystemsintelligence.github.io/survml/book/06-competing-risks-regression.html#ch:competing)).

## 2.3 Kaplan–Meier and Nelson–Aalen

The probability of surviving the interval up to $t_f$ given survival before it is estimated by $1-m_f/N_f$, and the survival function by the product of these conditional probabilities [[8](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-kaplan1958)]: $$
\tag{2.3}
\hat S(t)=\prod_{f:\,t_f\le t}\Bigl(1-\frac{m_f}{N_f}\Bigr).
$$

Its variance is estimated by Greenwood’s formula $\widehat{\operatorname{Var}}\,\hat S(t)=\hat S(t)^2\sum_{t_f\le t}m_f/[N_f(N_f-m_f)]$, and pointwise confidence intervals are computed on the log–log scale, which keeps them inside $[0,1]$ [[11](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-klein2003)]. The Nelson–Aalen estimator of the cumulative hazard sums the conditional event rates [[31](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-nelson1972), [32](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-aalen1978)]: $$
\tag{2.4}
\hat\Lambda(t)=\sum_{f:\,t_f\le t}\frac{m_f}{N_f}.
$$

In `survml` both are classes with a `fit(time, event, weights=None, entry=None)` method; the fitted `KaplanMeier` offers the curve with its confidence band, `predict(t)`, `quantile(p)`, `median_` and `rmst(tau)`. The test suite checks them against `lifelines` to machine precision, including delayed entry, and checks that integer weights give the same curve as replicated rows.

## 2.4 Parametric models and weighted likelihood

A parametric model $f(t\mid\boldsymbol{\Theta})$ is fitted by maximizing the censored log-likelihood: an event contributes its density, a censored time its survival probability. With case weights $r_n$, $$
\tag{2.5}
\ell(\boldsymbol{\Theta})=\sum_{n=1}^{N} r_n\bigl[\delta_n\log f(t_n\mid\boldsymbol{\Theta})+(1-\delta_n)\log S(t_n\mid\boldsymbol{\Theta})\bigr].
$$

For the Weibull model (2.2) the score equations separate. With $R=\sum_n r_n\delta_n$ the weighted number of events, $$
\tag{2.6}
\theta^{\beta}=\frac{\sum_n r_n t_n^{\beta}}{R},\qquad
\frac{R}{\beta}+\sum_n r_n\delta_n\log t_n-R\,\frac{\sum_n r_n t_n^{\beta}\log t_n}{\sum_n r_n t_n^{\beta}}=0,
$$

so the shape is the root of a monotone function of one variable and the scale follows in closed form. Without censoring ($\delta_n\equiv1$) these are exactly the M-step equations of the mixture algorithm of Csalódi et al. [[2](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-csalodi2021mixture)]; `survml.distributions` solves them by Brent’s method and fits the exponential, log-normal and log-logistic models by numerical optimization of (2.5).

## 2.5 Competing risks

Often a subject can experience one of several events, and the first one ends the observation of the others: a student graduates or drops out, a patient progresses to a malignancy or dies of another cause. With causes $c=1,\dots,C$ the observation is $(t_n,\delta_n)$ with $\delta_n\in\{0,1,\dots,C\}$. Two hazards describe cause $c$ [[33](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-putter2007)]. The *cause-specific* hazard $$
\tag{2.7}
h^{c}_{CS}(t)=\lim_{\Delta t\to0}\frac{P(t\le T<t+\Delta t,\ \text{cause}=c\mid T\ge t)}{\Delta t}
$$

is the rate among those still free of *any* event; the *subdistribution* hazard [[14](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-fine1999)] $$
\tag{2.8}
h^{c}_{SD}(t)=\lim_{\Delta t\to0}\frac{P(t\le T<t+\Delta t,\ \text{cause}=c\mid T\ge t\ \text{or}\ (T<t,\ \text{cause}\ne c))}{\Delta t}
$$

keeps the subjects of competing events in the risk set, as if they could never experience cause $c$. The quantity of interest is the *cumulative incidence function*$\mathrm{CIF}_c(t)=P(T\le t,\ \text{cause}=c)$, the probability of failing from cause $c$ by time $t$. One minus the Kaplan–Meier curve of cause $c$, with the other events censored, overestimates it: censoring pretends that the dead could still progress. The Aalen–Johansen estimator [[33](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-putter2007)] multiplies the cause-specific rate with the all-cause survival just before: $$
\tag{2.9}
\widehat{\mathrm{CIF}}_c(t)=\sum_{f:\,t_f\le t}\hat S(t_{f-1})\,\frac{m_{c,f}}{N_f},
$$

and the curves of all causes add up to $1-\hat S(t)$. Figure [2.2](https://complexsystemsintelligence.github.io/survml/book/02-classical-building-blocks.html#fig:found:aj) shows the difference on the MGUS cohort: twenty years after the diagnosis the naive estimate of progression is 0.21, the cumulative incidence 0.10, because most patients die of other causes first. The test suite checks `AalenJohansen` against `scikit-survival`.

![Figure 2.2. Cumulative incidence of progression to a plasma cell malignancy and of death without progression in 1384 patients with monoclonal gammopathy (Aalen–](https://complexsystemsintelligence.github.io/survml/book/figures/01_basics/plot_01_kaplan_meier_2.svg)Figure 2.2. Cumulative incidence of progression to a plasma cell malignancy and of death without progression in 1384 patients with monoclonal gammopathy (Aalen–Johansen estimator). The dashed curve, one minus the Kaplan–Meier estimate with deaths censored, overestimates the probability of progression.

[Open in Colab](https://colab.research.google.com/github/ComplexSystemsIntelligence/survml/blob/gh-pages/notebooks/auto_examples/01_basics/plot_01_kaplan_meier.ipynb)[Example `plot_01_kaplan_meier.py` in the gallery](https://complexsystemsintelligence.github.io/survml/auto_examples/01_basics/plot_01_kaplan_meier.html)

```
mg = datasets.load_mgus2()
aj = sm.AalenJohansen().fit(mg["etime"] / 12, mg["event"])
naive = sm.KaplanMeier().fit(mg["etime"] / 12, mg["event"] == 1)
ax = viz.plot_cif(aj, names={1: "progression (PCM)", 2: "death without progression"})
ax.step(naive.timeline_, 1 - naive.survival_, where="post", color="#8A96A3", ls="--", lw=1,
        label="1 − KM of progression (biased)")
ax.legend(frameon=False, fontsize=8)
ax.set_xlabel("years since diagnosis")
print("CIF of progression at 20 years:", aj.predict([20], 1)[0].round(3),
      " 1-KM:", naive.cdf([20])[0].round(3))
```

## 2.6 Comparing survival curves

The log-rank test compares the survival of $k$ groups [[34](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-peto1972)]. At every event time the observed events of group $j$, $m_{jf}$, are compared with their expectation under the null hypothesis of equal hazards, $E_{jf}=N_{jf}m_f/N_f$; the weighted sums $U_j=\sum_f W_f(m_{jf}-E_{jf})$ with the hypergeometric covariance give a $\chi^2$ statistic with $k-1$ degrees of freedom. The weights $W_f\equiv1$ give the log-rank test, which is most powerful under proportional hazards; the Fleming–Harrington weights $W_f=\hat S(t_{f-1})^{p}[1-\hat S(t_{f-1})]^{q}$ emphasize early ($p>0$) or late ($q>0$) differences [[35](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-harrington1982)]. `pairwise_logrank` compares all pairs and adjusts the p-values by Holm’s method.

![Figure 2.3. Kaplan–Meier curves with 95 % confidence bands of the two arms of the veterans’ lung cancer trial. The curves cross; the log-rank test finds no diff](https://complexsystemsintelligence.github.io/survml/book/figures/01_basics/plot_01_kaplan_meier_1.svg)Figure 2.3. Kaplan–Meier curves with 95 % confidence bands of the two arms of the veterans’ lung cancer trial. The curves cross; the log-rank test finds no difference ($\chi^2=0.008$, $p=0.93$).

Figure [2.3](https://complexsystemsintelligence.github.io/survml/book/02-classical-building-blocks.html#fig:found:km) shows the classical example of the veterans’ lung cancer trial: the curves cross, and neither the log-rank test ($p=0.93$) nor a test that emphasizes late differences ($p=0.37$) finds a difference. Crossing curves are a warning that a single hazard ratio would misrepresent the comparison; section [7.1](https://complexsystemsintelligence.github.io/survml/book/07-beyond-the-classical-toolbox.html#sec:beyond:rmst) returns to the trial with the restricted mean survival time.

```
vet = datasets.load_veteran()
fig, ax = plt.subplots(figsize=(6.4, 3.4))
for k, (arm, g) in enumerate(vet.groupby("treatment")):
    km = sm.KaplanMeier().fit(g["time"], g["status"])
    viz.plot_km(km, ax=ax, label=f"{arm} (median {km.median_:.0f} days)", color=["#285780", "#D55E00"][k])
ax.set_xlabel("days since randomization")
res = sm.logrank_test(vet["time"], vet["status"], vet["treatment"])
print(res)
```

## 2.7 The Cox model

The proportional hazards model of Cox [[9](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-cox1972)] relates the hazard to covariates $\mathbf{z}$, $$
\tag{2.10}
h(t\mid\mathbf{z})=h_0(t)\exp(\mathbf{z}^{\mathsf{T}}\boldsymbol{\gamma}),\qquad S(t\mid\mathbf{z})=S_0(t)^{\exp(\mathbf{z}^{\mathsf{T}}\boldsymbol{\gamma})},
$$

leaves the baseline hazard $h_0$ unspecified and estimates $\boldsymbol{\gamma}$ by maximizing the partial likelihood; $\exp(\gamma_k)$ is the hazard ratio of a unit increase of $z_k$. The baseline cumulative hazard follows from a weighted Nelson–Aalen (Breslow) estimator. The model assumes that the hazard ratios are constant in time; the scaled Schoenfeld residuals test this assumption [[36](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-grambsch1994)], and a covariate that violates it can become a stratification variable with its own baseline. `survml` uses the Cox model of `lifelines` [[22](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-davidsonpilon2019)] and builds on it in chapter [8](https://complexsystemsintelligence.github.io/survml/book/08-root-causes-of-long-durations.html#ch:durations); survival stacking (section [7.3](https://complexsystemsintelligence.github.io/survml/book/07-beyond-the-classical-toolbox.html#sec:beyond:stacking)) gives a classifier-based approximation of it.

## 2.8 The bootstrap

Many integrated estimators have no tractable variance: the confidence of a rule found by pattern mining, multiplied by a Kaplan–Meier curve of the subset of subjects that support it, is a complicated function of the data. The nonparametric bootstrap [[37](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-efron1994)] redraws the subjects with replacement, recomputes the curve on every redrawn sample and takes the pointwise $\alpha/2$ and $1-\alpha/2$ percentiles as a band. `bootstrap_band(statistic, n, n_boot)` implements it for any curve-valued statistic; chapter [5](https://complexsystemsintelligence.github.io/survml/book/05-sequential-patterns-with-time-dependent.html#ch:sequences) uses it for the time-dependent confidences.

In a nutshell — Classical building blocks

Censored data are summarized by risk sets $N_f$ and event counts $m_f$; with weights both become sums of weights. The Kaplan–Meier estimator multiplies the conditional survival probabilities $1-m_f/N_f$; the Nelson–Aalen estimator sums the rates $m_f/N_f$; the Aalen–Johansen estimator weights the cause-specific rates by the all-cause survival and gives the cumulative incidence of competing risks. Parametric models maximize the weighted censored likelihood (2.5); for the Weibull model its solution is one root and one closed form. Log-rank tests compare curves, the Cox model relates hazards to covariates, the bootstrap gives bands where no formula does.
