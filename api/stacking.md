> Survival stacking: any binary classifier becomes a survival model. Survival stacking (Craig, Zhong and Tibshirani, 2025, Int. J. Biostat.

Source: https://complexsystemsintelligence.github.io/survml/api/stacking.html

# Survival stacking

Survival stacking: any binary classifier becomes a survival model.

Survival stacking (Craig, Zhong and Tibshirani, 2025, Int. J. Biostat. 21: 37–51, preprint arXiv:2107.13480) casts a censored time-to-event problem as a classification problem. For every period (risk-set time) the subjects still at risk form a block of rows with their covariates and an encoding of the time; the response is 1 for the subjects who fail in the period and 0 for the others. The blocks are stacked and a classifier learns the discrete hazard

$$
h(t_k\mid\mathbf x)=P(T\in(t_{k-1},t_k]\mid T>t_{k-1},\mathbf x),\qquad
\hat S(t_k\mid\mathbf x)=\prod_{l\le k}\bigl[1-\hat h(t_l\mid\mathbf x)\bigr].
$$

With a one-hot time encoding and logistic regression the method is approximately the Cox model (the time coefficients play the role of the baseline hazard); with gradient boosting or random forests it gives non-linear survival models with the classifier’s own interpretation tools. Periods are the distinct event times, or `n_bins` quantile intervals of the event times for large samples (the discrete-time hazard model of Tutz and Schmid, 2016).

Classifiers as discrete-time survival models.

## Classes

| [`SurvivalStacking`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.stacking.SurvivalStacking.html#survml.stacking.SurvivalStacking)([estimator, n_bins, ...]) | Discrete-time survival model learned by any probabilistic classifier. |
|---|---|

## Functions

| [`stack`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.stacking.stack.html#survml.stacking.stack)(X, time, event, cuts[, time_encoding]) | Build the stacked (person-period) data set. |
|---|---|
