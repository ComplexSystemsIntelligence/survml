> Cluster-weighted mixtures of local survival models (integrated survival analysis + EM clustering).

Source: https://complexsystemsintelligence.github.io/survml/api/mixture.html

# Mixtures of local survival models

Cluster-weighted mixtures of local survival models (integrated survival analysis + EM clustering).

A heterogeneous population is a mixture of $M$ homogeneous local models, each with its own survival dynamics and its own operating region in the space of the explanatory variables (Csalódi, Bagyura and Abonyi, 2021, IEEE Access 9: 152288–152299; Csalódi, Birkner and Abonyi, 2021, Data 6: 125; Csalódi, 2024, PhD thesis, ch. 3). The joint density of a survival time $t$, continuous variables $\mathbf x^c$ and discrete variables $\mathbf x^d$ is

$$
p(t,\mathbf x^c,\mathbf x^d)=\sum_{j=1}^M p(t\mid j)\,p(\mathbf x^c\mid j)\,p(\mathbf x^d\mid j)\,p(j),
$$

with a parametric lifetime model $p(t\mid j)$ (Weibull by default, see [`survml.distributions`](https://complexsystemsintelligence.github.io/survml/api/distributions.html#module-survml.distributions)), a multivariate Gaussian $p(\mathbf x^c\mid j)$ with centre $\mathbf v_j$ and covariance $\mathbf F_j$, and independent categorical $p(x^d_q\mid j)$. The parameters are estimated by expectation–maximization; the posterior memberships

$$
p(j\mid t_n,\mathbf x_n)=\frac{p(t_n\mid j)p(\mathbf x^c_n\mid j)p(\mathbf x^d_n\mid j)p(j)}{\sum_l p(t_n\mid l)p(\mathbf x^c_n\mid l)p(\mathbf x^d_n\mid l)p(l)}
$$

form a soft clustering of the subjects by the similarity of their survival *and* their covariates. With a diagonal covariance each cluster is a Takagi–Sugeno fuzzy rule whose antecedents are Gaussian membership functions $A_{j,i}(x_i)=\exp[-\tfrac12(x_i-v_{j,i})^2/\sigma_{j,i}^2]$ and whose consequent is the local survival function ([`ClusterWeightedSurvival.to_rules()`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.mixture.ClusterWeightedSurvival.html#survml.mixture.ClusterWeightedSurvival.to_rules)).

## Additions of survml (new)

- **Censoring in the likelihood.** The time factor is $p(t_n\mid j)=f_j(t_n)^{\delta_n}S_j(t_n)^{1-\delta_n}$; without censoring it is the density of the original method and the Weibull M-step reduces to its closed-form updates (3.15)–(3.16).

- Interchangeable local models (Weibull, exponential, log-normal, log-logistic).

- Prediction for new subjects without an observed time: the gate $p(j\mid\mathbf x)$ and the mixture survival $S(t\mid\mathbf x)=\sum_j p(j\mid\mathbf x)S_j(t)$.

- Several random restarts, a covariance floor, exact parameter counts for AIC and BIC, and weighted Kaplan–Meier validation of every cluster.

Cluster-weighted mixtures fitted by EM, model selection and fuzzy rules.

## Classes

| [`ClusterWeightedSurvival`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.mixture.ClusterWeightedSurvival.html#survml.mixture.ClusterWeightedSurvival)([n_components, ...]) | Mixture of local parametric survival models with Gaussian and categorical gates. |
|---|---|
| [`FuzzyRule`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.mixture.FuzzyRule.html#survml.mixture.FuzzyRule)(cluster, weight, antecedents, ...) | One rule of the fuzzy rule base read from a fitted mixture. |

## Functions

| [`select_n_components`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.mixture.select_n_components.html#survml.mixture.select_n_components)(time[, event, Xc, Xd, ...]) | Fit mixtures with several numbers of clusters and compare AIC and BIC. |
|---|---|
