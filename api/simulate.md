> Synthetic data with known ground truth for tests, examples and the book. make_weibull_mixture() — clusters with Weibull survival, Gaussian and categorical covariates, independent censoring (chapter 3);

Source: https://complexsystemsintelligence.github.io/survml/api/simulate.html

# Simulated data

Synthetic data with known ground truth for tests, examples and the book.

- [`make_weibull_mixture()`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.simulate.make_weibull_mixture.html#survml.simulate.make_weibull_mixture) — clusters with Weibull survival, Gaussian and categorical covariates, independent censoring (chapter 3);

- [`make_period_events()`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.simulate.make_period_events.html#survml.simulate.make_period_events) — students with failed courses per semester and competing outcomes whose hazards depend on the failures (chapter 4);

- [`make_event_log()`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.simulate.make_event_log.html#survml.simulate.make_event_log) — traces whose continuations have known probabilities and exponential delays, with administrative censoring and a terminal event (chapter 5);

- [`make_competing_risks()`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.simulate.make_competing_risks.html#survml.simulate.make_competing_risks) — the Fine–Gray simulation design;

- [`make_cure()`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.simulate.make_cure.html#survml.simulate.make_cure) — a logistic–Weibull mixture cure population;

- [`make_type1_censored()`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.simulate.make_type1_censored.html#survml.simulate.make_type1_censored) — log-normal times with fully observed, covariate-dependent censoring times (conformal bounds).

Generators with known truth.

## Functions

| [`make_weibull_mixture`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.simulate.make_weibull_mixture.html#survml.simulate.make_weibull_mixture)([n, scales, shapes, ...]) | Mixture of Weibull clusters with Gaussian (`x0,x1`) and categorical (`d0`) gates. |
|---|---|
| [`make_period_events`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.simulate.make_period_events.html#survml.simulate.make_period_events)([n, n_periods, items, ...]) | Subjects with failed items per period and outcomes 1 = dropout, 2 = graduation, 0 = censored. |
| [`make_event_log`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.simulate.make_event_log.html#survml.simulate.make_event_log)([n, p_b, mean_ab, p_c, ...]) | Traces starting with `A` (70 %) or `Q`; `A` continues with `B` with probability `p_b` after an exponential delay, `B` with `C`; `death` is terminal; administrative censoring. |
| [`make_competing_risks`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.simulate.make_competing_risks.html#survml.simulate.make_competing_risks)([n, beta, p, ...]) | Fine and Gray (1999) design: $F_1(t\|x)=1-[1-p(1-e^{-t})]^{\exp(x^\top\beta)}$. |
| [`make_cure`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.simulate.make_cure.html#survml.simulate.make_cure)([n, gamma, eta, scale, shape, ...]) | Logistic incidence on `z`, Weibull PH latency on `x`. |
| [`make_type1_censored`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.simulate.make_type1_censored.html#survml.simulate.make_type1_censored)([n, random_state]) | Log-normal-type times depending on `a`; censoring times depending on `b`, observed for all. |
