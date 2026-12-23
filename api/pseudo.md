> Pseudo-observations: regression on survival probabilities, restricted means and cumulative incidences. A censored outcome has no value for every subject, but an estimator hatθ computed from all subjects does.

Source: https://complexsystemsintelligence.github.io/survml/api/pseudo.html

# Pseudo-observations

Pseudo-observations: regression on survival probabilities, restricted means and cumulative incidences.

A censored outcome has no value for every subject, but an estimator $\hat\theta$ computed from all subjects does. The jackknife pseudo-observation of subject $i$,

$$
\hat\theta_i = n\hat\theta-(n-1)\hat\theta_{-i},
$$

behaves like an uncensored observation of $\theta$ for that subject (Andersen, Klein and Rosthøj, 2003, Biometrika 90: 15–27; Andersen and Perme, 2010, Stat. Methods Med. Res. 19: 71–99). Generalized estimating equations on the pseudo-observations then give regression models for quantities with no partial likelihood of their own: survival at fixed times, restricted mean survival time, cumulative incidence of competing risks.

The leave-one-out Kaplan–Meier curves are computed in closed form for all subjects at once.

Jackknife pseudo-observations and GEE regression.

## Classes

| [`PseudoRegression`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.pseudo.PseudoRegression.html#survml.pseudo.PseudoRegression)([kind, times, tau, cause, ...]) | Generalized estimating equations on pseudo-observations. |
|---|---|

## Functions

| [`pseudo_observations`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.pseudo.pseudo_observations.html#survml.pseudo.pseudo_observations)(time, event[, kind, ...]) | Jackknife pseudo-observations. |
|---|---|
