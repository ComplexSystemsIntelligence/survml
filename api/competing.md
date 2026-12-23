> Competing-risks regression: the Fine–Gray proportional subdistribution hazards model. When a subject can fail from several causes, the probability of failing from cause c by time t is the cumulative incidence F_c(tmidmathbf x).

Source: https://complexsystemsintelligence.github.io/survml/api/competing.html

# Fine-Gray regression

Competing-risks regression: the Fine–Gray proportional subdistribution hazards model.

When a subject can fail from several causes, the probability of failing from cause $c$ by time $t$ is the cumulative incidence $F_c(t\mid\mathbf x)$. Fine and Gray (1999, JASA 94: 496–509) model its subdistribution hazard

$$
\lambda_c(t\mid\mathbf x)=\lambda_{c,0}(t)\exp(\mathbf x^\top\boldsymbol\beta),\qquad
F_c(t\mid\mathbf x)=1-\exp\bigl[-\Lambda_{c,0}(t)e^{\mathbf x^\top\boldsymbol\beta}\bigr],
$$

so that $\exp(\beta_k)$ is a subdistribution hazard ratio that acts directly on the cumulative incidence. Subjects who failed from a competing cause stay in the risk set with the inverse-probability-of-censoring weight $w_i(u)=\hat G(u-)/\hat G(\min(u,T_i)-)$, where $\hat G$ is the Kaplan–Meier curve of the censoring times. The estimator maximizes the weighted partial likelihood (Breslow ties) by Newton–Raphson; the baseline cumulative subdistribution hazard is the weighted Breslow estimator.

Neither `lifelines` nor `sksurv` fits this model; survml’s version is checked against simulation from the Fine–Gray design and against the Aalen–Johansen estimator (which it reproduces without covariates).

The robust (sandwich) variance uses the score residuals of the weighted partial likelihood and treats $\hat G$ as known, which ignores a usually small term of the exact variance of Fine and Gray.

Proportional subdistribution hazards model.

## Classes

| [`FineGray`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.competing.FineGray.html#survml.competing.FineGray)([cause, penalizer, max_iter, tol, ...]) | Fine–Gray proportional subdistribution hazards regression. |
|---|---|
