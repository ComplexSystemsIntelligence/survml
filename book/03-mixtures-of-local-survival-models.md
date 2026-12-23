# 3 Mixtures of local survival models

> Populations are rarely homogeneous: they consist of groups with different survival dynamics, and the groups are defined by the values of the explanatory variables.

Source: https://complexsystemsintelligence.github.io/survml/book/03-mixtures-of-local-survival-models.html

# 3 Mixtures of local survival models

Populations are rarely homogeneous: they consist of groups with different survival dynamics, and the groups are defined by the values of the explanatory variables. This chapter presents the integrated survival analysis and expectation–maximization-based clustering of Csalódi, Bagyura and Abonyi [[2](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-csalodi2021mixture)]: a mixture of local Weibull models whose operating regions are Gaussian in the continuous variables and categorical in the discrete ones, estimated by EM and read as Takagi–Sugeno fuzzy rules. We first motivate the model, then derive its likelihood — extended to censored data — and the EM algorithm, discuss the choice of the number of clusters and the validation of the local models, and finally apply it to simulated data with a known truth and to 2982 breast cancer patients.

## 3.1 Heterogeneous populations

The Kaplan–Meier estimator handles explanatory variables by stratification, which is natural for a few categories and arbitrary for continuous variables: every cut point is a decision, and the strata multiply. The Cox model handles both kinds of variables, but in one global form: every covariate multiplies the hazard by the same factor at every time. A population that consists of groups with different dynamics — students who leave in the first semester and students who stay until the end, batteries that fail early and batteries that wear out slowly — violates this assumption, and the violation is not a nuisance to be tested away but the structure to be discovered.

A *mixture of local models* describes such a population directly [[38](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-mclachlan2000)]. Each local model has its own survival function and its own operating region in the variable space; the regions overlap softly, and a subject belongs to every local model with a probability. The idea of partitioning the input space and attaching a simple model to every part is the core of cluster-weighted modelling [[39](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-gershenfeld1999)] and of the identification of Takagi–Sugeno fuzzy models by fuzzy clustering [[40](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-takagi1985), [41](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-abonyi2002)]. Csalódi et al. brought it to survival analysis, with the local survival times as part of the similarity that defines the clusters [[2](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-csalodi2021mixture), [3](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-csalodi2021covid)]: two subjects are similar if their covariates *and* their survival are similar. Deep survival machines follow a related idea with neural networks as gates [[42](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-nagpal2021)]; the Gaussian gates used here keep the model interpretable.

## 3.2 The model

Let every subject be described by its survival time $t$, its event indicator $\delta$, a vector of continuous variables $\mathbf{x}^c\in\mathbb{R}^{N_c}$ and a vector of discrete variables $\mathbf{x}^d$ with $N_d$ components. The joint density is a mixture of $M$ components, $$
\tag{3.1}
p(t,\mathbf{x}^c,\mathbf{x}^d)=\sum_{j=1}^{M}p(t\mid j)\,p(\mathbf{x}^c\mid j)\,p(\mathbf{x}^d\mid j)\,p(j),
$$

where $p(j)=\omega_j$ is the weight of cluster $j$ ($\sum_j\omega_j=1$) and the three factors are assumed to be independent within a cluster. The *survival factor* is a Weibull model with scale $\theta_j$ and shape $\beta_j$; for censored data the density is replaced by the likelihood contribution of section [2.4](https://complexsystemsintelligence.github.io/survml/book/02-classical-building-blocks.html#sec:found:ml), $$
\tag{3.2}
p(t\mid j)=f_j(t)^{\delta}\,S_j(t)^{1-\delta},\qquad S_j(t)=\exp\bigl[-(t/\theta_j)^{\beta_j}\bigr].
$$

The original method of the thesis [[1](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-csalodi2024thesis)] uses the density $f_j(t)$ for every subject; (3.2) is its generalization to censored samples (new in `survml`) and reduces to it when $\delta\equiv1$. The family is interchangeable: `distribution="lognormal"`, `"loglogistic"` or `"exponential"` replace the Weibull factor.

The *continuous gate* is a multivariate Gaussian with centre $\mathbf{v}_j$ and covariance $\mathbf{F}_j$, $$
\tag{3.3}
p(\mathbf{x}^c\mid j)=\frac{1}{(2\pi)^{N_c/2}\left\lvert \mathbf{F}_j \right\rvert^{1/2}}\exp\Bigl[-\tfrac12(\mathbf{x}^c-\mathbf{v}_j)^{\mathsf{T}}\mathbf{F}_j^{-1}(\mathbf{x}^c-\mathbf{v}_j)\Bigr],
$$

which defines the operating region of the local model in the space of the continuous variables. The *discrete gate* treats the discrete variables as independent categorical variables, $$
\tag{3.4}
p(\mathbf{x}^d\mid j)=\prod_{q=1}^{N_d}p(x^d_q\mid j).
$$

##### 3.2.0.0.1 Fuzzy rules.

When $\mathbf{F}_j$ is diagonal, the Gaussian factorizes into one-dimensional membership functions $$
\tag{3.5}
A_{j,i}(x^c_i)=\exp\Bigl[-\frac12\frac{(x^c_i-v_{j,i})^2}{\sigma^2_{j,i}}\Bigr],
$$

and every cluster becomes a Takagi–Sugeno fuzzy rule [[40](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-takagi1985)] $$
r_j:\ \text{if } x^c_1 \text{ is } A_{j,1} \text{ and}\dots\text{and } x^c_{N_c} \text{ is } A_{j,N_c}\ \text{then } S(t)=\exp\bigl[-(t/\theta_j)^{\beta_j}\bigr]\quad[\omega_j],
$$

whose consequent is a whole survival function. With a full covariance the rule is the projection of the cluster on the axes; it neglects the correlations but remains a faithful summary of the location and width of the operating region [[41](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-abonyi2002)]. The membership functions also categorize the continuous variables: the range of age in which the local model of the young, high-risk patients operates is a data-driven category, not a chosen cut point.

## 3.3 Estimation by expectation–maximization

The parameters $\boldsymbol{\Theta}=\{\omega_j,\theta_j,\beta_j,\mathbf{v}_j,\mathbf{F}_j,p(x^d_q=z\mid j)\}$ maximize the log-likelihood $$
\tag{3.6}
\ell(\boldsymbol{\Theta})=\sum_{n=1}^{N}\log\sum_{j=1}^{M}p(t_n\mid j)\,p(\mathbf{x}^c_n\mid j)\,p(\mathbf{x}^d_n\mid j)\,\omega_j .
$$

The cluster labels are missing data, and the EM algorithm [[43](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-dempster1977)] alternates two steps. The **E-step** computes the posterior membership of every subject in every cluster, $$
\tag{3.7}
p(j\mid t_n,\mathbf{x}_n)=\frac{p(t_n\mid j)\,p(\mathbf{x}^c_n\mid j)\,p(\mathbf{x}^d_n\mid j)\,\omega_j}{\sum_{l}p(t_n\mid l)\,p(\mathbf{x}^c_n\mid l)\,p(\mathbf{x}^d_n\mid l)\,\omega_l},
$$

a soft clustering by the similarity of survival and covariates. The **M-step** maximizes the expected complete-data log-likelihood with these memberships as weights $r_{nj}=p(j\mid t_n,\mathbf{x}_n)$: $$
\tag{3.8}
\omega_j=\frac1N\sum_n r_{nj},\qquad
\mathbf{v}_j=\frac{\sum_n r_{nj}\mathbf{x}^c_n}{\sum_n r_{nj}},\qquad
\mathbf{F}_j=\frac{\sum_n r_{nj}(\mathbf{x}^c_n-\mathbf{v}_j)(\mathbf{x}^c_n-\mathbf{v}_j)^{\mathsf{T}}}{\sum_n r_{nj}},
$$

the categorical probabilities are the weighted relative frequencies $p(x^d_q=z\mid j)=\sum_n r_{nj}\mathbb 1\{x^d_{n,q}=z\}/\sum_n r_{nj}$ — equivalent to the Bayes-rule form of the original paper [[2](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-csalodi2021mixture)] — and the Weibull parameters solve the weighted equations (2.6) with $r_n=r_{nj}$. Every step increases (3.6); the iteration stops when the relative change falls below a tolerance.

Two practical details matter. EM finds a local maximum, so `survml` starts from several initial partitions (k-means on the standardized $[\log t,\mathbf{x}^c,\mathbf{x}^d]$ with random seeds) and keeps the best solution. And a Gaussian can collapse onto a group of identical values — a variable with many zeros, such as a hormone receptor below the detection limit — which drives the likelihood to infinity; a floor on the variances, `reg_covar` times the variance of each variable, prevents it.

![Algorithm 3.1. Cluster-weighted mixture of local survival models](https://complexsystemsintelligence.github.io/survml/book/pics/03_mixtures-alg-mix.svg)Algorithm 3.1. Cluster-weighted mixture of local survival models

## 3.4 Number of clusters and validation

The number of clusters is chosen by information criteria [[44](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-akaike1974), [45](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-schwarz1978)], $$
\tag{3.9}
\mathrm{AIC}=2K-2\ell,\qquad \mathrm{BIC}=K\log N-2\ell,
$$

where $K$ is the number of free parameters: $M-1$ weights, $2M$ survival parameters, $MN_c$ centres, $MN_c(N_c+1)/2$ covariance elements ($MN_c$ for diagonal covariances) and $M\sum_q(L_q-1)$ categorical probabilities for discrete variables with $L_q$ levels. (The thesis counts the full $N_c\times N_c$ matrices and all level probabilities; the free-parameter count is the one that the asymptotic theory of the criteria requires.) BIC penalizes complexity more and is consistent; AIC tends to choose more clusters. `select_n_components` fits a range of models and returns the table and the best model. When the criteria keep decreasing — as they do in large, genuinely heterogeneous samples — the gain per added cluster is the better guide: a cluster that improves BIC by less than the previous ones adds detail, not structure.

The local models are *validated* against the data with the membership-weighted Kaplan–Meier curves: the Kaplan–Meier estimator with weights $r_{nj}$ is the empirical survival of cluster $j$, and a local Weibull model that departs from it is a poor description of its cluster. For a validation sample the same comparison uses the memberships predicted for the new subjects. For prediction without an observed time, only the gates are available: $$
\tag{3.10}
p(j\mid\mathbf{x})=\frac{p(\mathbf{x}^c\mid j)\,p(\mathbf{x}^d\mid j)\,\omega_j}{\sum_l p(\mathbf{x}^c\mid l)\,p(\mathbf{x}^d\mid l)\,\omega_l},\qquad
S(t\mid\mathbf{x})=\sum_j p(j\mid\mathbf{x})\,S_j(t).
$$

In a nutshell — Mixtures of local survival models

The population is a mixture of local models, each with a Weibull survival function and a Gaussian–categorical operating region. EM alternates memberships (3.7) and weighted estimates: weighted means and covariances of the variables, weighted level frequencies, and the weighted censored Weibull fit, a one-dimensional root and a closed form. The clusters are chosen by BIC or AIC, validated by membership-weighted Kaplan–Meier curves, read as fuzzy rules with survival consequents, and used for prediction through the gate (3.10).

## 3.5 Recovering known clusters

Three groups of 1500 simulated subjects differ in their Weibull survival (scales 2, 6 and 15, shapes 0.8, 2 and 4), in two Gaussian variables and in a categorical variable that agrees with the group in 80 % of the cases; uniform censoring hides a quarter of the times.

```
t, e, Xc, Xd, truth = make_weibull_mixture(1500, random_state=0)
table, model = sm.select_n_components(t, e, Xc, Xd, n_components=range(1, 6), criterion="bic",
                                      n_init=3, random_state=1)
print(table.round(1))
print(model.summary().round(2))
```

BIC is smallest at three clusters (15 153, against 16 587 for two and 15 198 for four); AIC barely distinguishes three, four and five clusters. The estimated local models have scales 1.98, 5.75, 15.76 and shapes 0.80, 1.80, 4.15, and the hard labels agree with the true groups for 98.9 % of the subjects. Figure [3.1](https://complexsystemsintelligence.github.io/survml/book/03-mixtures-of-local-survival-models.html#fig:mix:synthetic) shows that the local Weibull curves follow the membership-weighted Kaplan–Meier curves closely; the population curve, the weighted sum of the local ones, is a shape that no single Weibull distribution could produce.

![Figure 3.1. Local Weibull models (solid) and membership-weighted Kaplan–Meier curves (dashed) of three simulated clusters; the dotted curve is the population su](https://complexsystemsintelligence.github.io/survml/book/figures/02_mixtures/plot_01_synthetic_mixture_1.svg)Figure 3.1. Local Weibull models (solid) and membership-weighted Kaplan–Meier curves (dashed) of three simulated clusters; the dotted curve is the population survival of the mixture.

[Open in Colab](https://colab.research.google.com/github/ComplexSystemsIntelligence/survml/blob/gh-pages/notebooks/auto_examples/02_mixtures/plot_01_synthetic_mixture.ipynb)[Example `plot_01_synthetic_mixture.py` in the gallery](https://complexsystemsintelligence.github.io/survml/auto_examples/02_mixtures/plot_01_synthetic_mixture.html)

## 3.6 Breast cancer patients

The Rotterdam tumour bank contains 2982 patients operated for primary breast cancer between 1978 and 1993 [[25](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-royston2013rotterdam)]. The outcome is relapse-free survival (recurrence or death, whichever comes first, in years); 1713 events were observed. The continuous variables are age and the logarithms of the progesterone and oestrogen receptor levels; the discrete ones are tumour grade, tumour size, the number of positive lymph nodes (0, 1–3, 4 or more), chemotherapy and hormonal therapy.

```
rot = datasets.load_rotterdam()
time = rot["rfs_time"] / 365.25
event = rot["rfs_event"]
Xc = pd.DataFrame({"age": rot["age"], "log_pgr": np.log1p(rot["pgr"]), "log_er": np.log1p(rot["er"])})
Xd = pd.DataFrame({"grade": rot["grade"].astype(str), "size": rot["size"],
                   "nodes": pd.cut(rot["nodes"], [-1, 0, 3, 100], labels=["0", "1-3", "4+"]).astype(str),
                   "chemo": rot["chemo"].astype(str), "hormon": rot["hormon"].astype(str)})
table, _ = sm.select_n_components(time, event, Xc, Xd, range(1, 7), n_init=3, reg_covar=0.02, random_state=0)
table["bic gain"] = -table["bic"].diff()
print(table[["loglik", "n_parameters", "aic", "bic", "bic gain"]].round(0))
```

A fifth of the patients have no detectable progesterone receptor ($\log(1+\text{pgr})=0$); the variance floor `reg_covar=0.02` keeps a Gaussian from collapsing onto this point mass. Both criteria decrease up to six clusters, but the improvement of BIC drops from 1896, 1340 and 651 for the second, third and fourth clusters to 185 and 202 for the fifth and sixth. Four clusters capture the structure; more clusters split it.

```
model = sm.ClusterWeightedSurvival(4, n_init=5, reg_covar=0.02, random_state=0).fit(time, event, Xc, Xd)
summary = model.summary()
print(summary[["weight", "scale", "shape", "median", "age centre", "log_pgr centre"]].round(2))
for var in ("nodes", "size", "chemo"):
    print(model.discrete_probs_[var].round(2))
```

The four local models have a clear clinical reading (figure [3.2](https://complexsystemsintelligence.github.io/survml/book/03-mixtures-of-local-survival-models.html#fig:mix:rotterdam)):

- a node-negative, low-risk group with high progesterone receptor levels (33 % of the patients, median relapse-free survival 10.1 years, almost no chemotherapy and small tumours);

- a node-negative group with low receptor levels (20 %, median 10.0 years but a decreasing hazard, shape 0.93);

- young, node-positive patients treated with chemotherapy (19 %, mean age 45, median 6.7 years);

- older node-positive patients with larger tumours, mostly without chemotherapy (27 %, mean age 64, 65 % with four or more positive nodes, median 3.3 years).

The shapes of the two node-positive clusters are close to one (0.98–0.99): their hazard is nearly constant, while the low-risk, high-receptor cluster has an increasing hazard (1.19), a late risk of recurrence that a proportional hazards model with the same covariates could not represent. The membership-weighted Kaplan–Meier curves validate the local models, and the membership functions (figure [3.3](https://complexsystemsintelligence.github.io/survml/book/03-mixtures-of-local-survival-models.html#fig:mix:memberships)) show the operating regions: the young chemotherapy group is narrow in age, the low-receptor group is defined by the progesterone receptor.

![Figure 3.2. Four local Weibull models of relapse-free survival of 2982 breast cancer patients (solid) and the membership-weighted Kaplan–Meier curves of the clu](https://complexsystemsintelligence.github.io/survml/book/figures/02_mixtures/plot_02_rotterdam_mixture_1.svg)Figure 3.2. Four local Weibull models of relapse-free survival of 2982 breast cancer patients (solid) and the membership-weighted Kaplan–Meier curves of the clusters (dashed).

[Open in Colab](https://colab.research.google.com/github/ComplexSystemsIntelligence/survml/blob/gh-pages/notebooks/auto_examples/02_mixtures/plot_02_rotterdam_mixture.ipynb)[Example `plot_02_rotterdam_mixture.py` in the gallery](https://complexsystemsintelligence.github.io/survml/auto_examples/02_mixtures/plot_02_rotterdam_mixture.html)

![Figure 3.3. Gaussian membership functions of the continuous variables: the antecedents of the four fuzzy rules. Colours as in figure 3.2 .](https://complexsystemsintelligence.github.io/survml/book/figures/02_mixtures/plot_02_rotterdam_mixture_2.svg)Figure 3.3. Gaussian membership functions of the continuous variables: the antecedents of the four fuzzy rules. Colours as in figure [3.2](https://complexsystemsintelligence.github.io/survml/book/03-mixtures-of-local-survival-models.html#fig:mix:rotterdam).

For a new patient without an observed time the gate (3.10) gives the cluster probabilities and the mixture survival; the last lines of the example print them for three patients.

— Practical hints

Transform skewed variables (logarithms of laboratory values) before clustering, and pass count variables with many zeros as discrete. Use several restarts (`n_init`); compare BIC with the gain per cluster. Always look at the weighted Kaplan–Meier validation: a local model that misses its cluster suggests another distribution family (`distribution=`). The clusters describe differences, not causes; a causal reading needs a design that supports it.

The same algorithm was used to study student dropout by the first-semester grades and the admission scores, the remaining useful life of lithium-ion batteries, the survival of prostate cancer patients by age, haemoglobin and treatment [[2](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-csalodi2021mixture)] and the COVID-19 mortality of countries by economic, urban and health indicators [[3](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-csalodi2021covid)]; in the last study the fuzzy rules showed how the local Weibull models of mortality depend on economic development.
