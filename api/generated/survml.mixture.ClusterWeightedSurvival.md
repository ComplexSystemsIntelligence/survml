> Mixture of local parametric survival models with Gaussian and categorical gates. Number of clusters (local models) M. Family of the local survival models.

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.mixture.ClusterWeightedSurvival.html

# survml.mixture.ClusterWeightedSurvival

classsurvml.mixture.ClusterWeightedSurvival(*n_components=2*, *distribution='weibull'*, *covariance='full'*, *max_iter=300*, *tol=1e-07*, *n_init=5*, *init='kmeans'*, *reg_covar=0.001*, *smoothing=0.001*, *random_state=None*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/mixture.html#ClusterWeightedSurvival)

Bases: [`object`](https://docs.python.org/3/builtins/functions.html#object)

Mixture of local parametric survival models with Gaussian and categorical gates.

Parameters:

**n_components**[`int`](https://docs.python.org/3/builtins/functions.html#int)

Number of clusters (local models) $M$.

**distribution**{“weibull”, “exponential”, “lognormal”, “loglogistic”}

Family of the local survival models.

**covariance**{“full”, “diag”}

Covariance of the continuous gate. `"diag"` gives the fuzzy rule base exactly; `"full"` is the multivariate model of the IEEE Access paper, whose fuzzy reading uses the variances only.

**max_iter, tol**[`int`](https://docs.python.org/3/builtins/functions.html#int), [`float`](https://docs.python.org/3/builtins/functions.html#float)

Stopping rule of the EM iterations (relative change of the log-likelihood).

**n_init**[`int`](https://docs.python.org/3/builtins/functions.html#int)

Number of restarts; the solution with the largest likelihood is kept.

**init**{“kmeans”, “random”}

Initial memberships: k-means on the standardized $[\log t,\mathbf x^c]$ (random seeds per restart) or random Dirichlet memberships.

**reg_covar**[`float`](https://docs.python.org/3/builtins/functions.html#float)

Added to the diagonal of every covariance (relative to the variances).

**smoothing**[`float`](https://docs.python.org/3/builtins/functions.html#float)

Additive smoothing of the categorical probabilities.

**random_state**[`int`](https://docs.python.org/3/builtins/functions.html#int) or `Generator`, `optional`

Attributes:

**weights_**[`ndarray`](https://numpy.org/doc/stable/reference/generated/numpy.ndarray.html#numpy.ndarray), `shape` (M,)

$p(j)$.

**scales_, shapes_**[`ndarray`](https://numpy.org/doc/stable/reference/generated/numpy.ndarray.html#numpy.ndarray)

Parameters of the local survival models.

**means_, covariances_**[`ndarray`](https://numpy.org/doc/stable/reference/generated/numpy.ndarray.html#numpy.ndarray)

$\mathbf v_j$ and $\mathbf F_j$ (`None` without continuous variables).

**discrete_probs_**[`dict`](https://docs.python.org/3/builtins/stdtypes.html#dict)

`{variable:DataFrame(clusters×levels)}` of $p(x^d_q=z\mid j)$.

**responsibilities_**[`ndarray`](https://numpy.org/doc/stable/reference/generated/numpy.ndarray.html#numpy.ndarray), `shape` (`N`, `M`)

Memberships $p(j\mid t_n,\mathbf x_n)$ of the training subjects.

**labels_**[`ndarray`](https://numpy.org/doc/stable/reference/generated/numpy.ndarray.html#numpy.ndarray)

Hard cluster labels.

**loglik_, aic_, bic_**[`float`](https://docs.python.org/3/builtins/functions.html#float)

**n_parameters_**[`int`](https://docs.python.org/3/builtins/functions.html#int)

**effective_events_**[`ndarray`](https://numpy.org/doc/stable/reference/generated/numpy.ndarray.html#numpy.ndarray)

Weighted number of events in every cluster; [`fit()`] warns below two.

**history_**[`list`](https://docs.python.org/3/builtins/stdtypes.html#list)`of`[`float`](https://docs.python.org/3/builtins/functions.html#float)

Log-likelihood after every iteration of the best restart.

cluster_kaplan_meier(*time=None*, *event=None*, *memberships=None*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/mixture.html#ClusterWeightedSurvival.cluster_kaplan_meier)

Membership-weighted Kaplan–Meier curves of the clusters (validation of the local models).

Defaults to the training sample and its posterior memberships; for a validation sample pass `time`, `event` and its memberships.

component_survival(*times*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/mixture.html#ClusterWeightedSurvival.component_survival)

$S_j(t)$ of the local models, shape (M, len(times)).

fit(*time*, *event=None*, *Xc=None*, *Xd=None*, *weights=None*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/mixture.html#ClusterWeightedSurvival.fit)

Estimate the mixture by EM.

Parameters:

**time**[array_like](https://numpy.org/doc/stable/glossary.html#term-array_like), `shape` (N,)

Survival times.

**event**[array_like](https://numpy.org/doc/stable/glossary.html#term-array_like), `optional`

1 = event, 0 = censored (default: all events).

**Xc**[array_like](https://numpy.org/doc/stable/glossary.html#term-array_like) or `DataFrame`, `optional`

Continuous explanatory variables.

**Xd**[array_like](https://numpy.org/doc/stable/glossary.html#term-array_like) or `DataFrame`, `optional`

Discrete (categorical) explanatory variables.

**weights**[array_like](https://numpy.org/doc/stable/glossary.html#term-array_like), `optional`

Case weights.

median_time(*Xc=None*, *Xd=None*, *grid=None*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/mixture.html#ClusterWeightedSurvival.median_time)

Median survival time of the mixture for each subject (numerical inversion).

membership_function(*variable*, *x*, *cluster*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/mixture.html#ClusterWeightedSurvival.membership_function)

Gaussian membership $A_{j,i}(x)=\exp[-\tfrac12(x-v_{j,i})^2/\sigma_{j,i}^2]$.

population_survival(*times*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/mixture.html#ClusterWeightedSurvival.population_survival)

Marginal survival $\sum_j p(j)S_j(t)$.

predict(*Xc=None*, *Xd=None*, *time=None*, *event=None*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/mixture.html#ClusterWeightedSurvival.predict)

Hard cluster labels (argmax of [`predict_proba()`]).

predict_proba(*Xc=None*, *Xd=None*, *time=None*, *event=None*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/mixture.html#ClusterWeightedSurvival.predict_proba)

Cluster memberships.

Without `time` the gate $p(j\mid\mathbf x)\propto p(\mathbf x^c|j)p(\mathbf x^d|j)p(j)$ (prediction for new subjects); with `time` (and `event`) the full posterior $p(j\mid t,\mathbf x)$ of the E-step.

sample(*n*, *random_state=None*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/mixture.html#ClusterWeightedSurvival.sample)

Draw `(time,cluster,Xc)` from the fitted mixture (continuous gates only).

score(*time*, *event=None*, *Xc=None*, *Xd=None*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/mixture.html#ClusterWeightedSurvival.score)

Mean log-likelihood of a (new) sample.

summary()[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/mixture.html#ClusterWeightedSurvival.summary)

One row per cluster: weight, survival parameters, median and mean time, gate centres.

survival_function(*times*, *Xc=None*, *Xd=None*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/mixture.html#ClusterWeightedSurvival.survival_function)

$S(t\mid\mathbf x)=\sum_j p(j\mid\mathbf x)S_j(t)$, shape (n, len(times)).

to_rules()[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/mixture.html#ClusterWeightedSurvival.to_rules)

Takagi–Sugeno fuzzy rules of the clusters (see [`FuzzyRule`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.mixture.FuzzyRule.html#survml.mixture.FuzzyRule)).
