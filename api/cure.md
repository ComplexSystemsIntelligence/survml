> Mixture cure models: a cured fraction that never experiences the event. When follow-up is long and the Kaplan–Meier curve levels off above zero, part of the population is cured (or immune, or loyal): it will never fail.

Source: https://complexsystemsintelligence.github.io/survml/api/cure.html

# Mixture cure models

Mixture cure models: a cured fraction that never experiences the event.

When follow-up is long and the Kaplan–Meier curve levels off above zero, part of the population is *cured* (or immune, or loyal): it will never fail. The mixture cure model (Boag, 1949; Farewell, 1982, Biometrics 38: 1041–1046; Peng and Dear, 2000, Biometrics 56: 237–243; Sy and Taylor, 2000, Biometrics 56: 227–236; review: Amico and Van Keilegom, 2018, Annu. Rev. Stat. Appl. 5: 311–342) writes the population survival as

$$
S(t\mid\mathbf z,\mathbf x)=1-\pi(\mathbf z)+\pi(\mathbf z)\,S_u(t\mid\mathbf x),
$$

with the *incidence*$\pi(\mathbf z)=1/(1+e^{-\mathbf z^\top\boldsymbol\gamma})$ (probability of being susceptible, logistic) and the *latency*$S_u$, the survival of the susceptible subjects, here a Weibull proportional hazards model $S_u(t\mid\mathbf x)=\exp[-(t/\theta)^\beta e^{\mathbf x^\top\boldsymbol\eta}]$.

The EM algorithm treats the cure status as missing: the E-step gives the posterior probability of susceptibility

$$
w_i=\delta_i+(1-\delta_i)\frac{\pi_i S_u(t_i)}{1-\pi_i+\pi_i S_u(t_i)},
$$

and the M-step fits a weighted logistic regression (incidence) and a weighted censored Weibull regression (latency). Standard errors come from the observed information of the marginal likelihood (numerical Hessian). The model is a close relative of the cluster-weighted mixtures of [`survml.mixture`](https://complexsystemsintelligence.github.io/survml/api/mixture.html#module-survml.mixture): two components, one of them with an infinite survival time.

Logistic-Weibull mixture cure model fitted by EM.

## Classes

| [`MixtureCure`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.cure.MixtureCure.html#survml.cure.MixtureCure)([max_iter, tol, conf_level]) | Logistic–Weibull mixture cure model fitted by EM. |
|---|---|
