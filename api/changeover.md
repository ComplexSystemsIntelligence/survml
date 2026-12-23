> Root causes of long durations by Cox regression (setup and changeover times). Ruppert, Csalódi and Abonyi (2021, Computers & Industrial Engineering 153: 107026) treat the duration of a machine setup as a survival time: the event…

Source: https://complexsystemsintelligence.github.io/survml/api/changeover.html

# Root causes of durations

Root causes of long durations by Cox regression (setup and changeover times).

Ruppert, Csalódi and Abonyi (2021, Computers & Industrial Engineering 153: 107026) treat the duration of a machine setup as a survival time: the event is the end of the changeover, and a longer “survival” is a loss. A Cox model with categorical factors (product, operator, shift, machine) gives the factors that significantly prolong the changeovers — the root causes that the single-minute exchange of die (SMED) philosophy wants to remove. The same analysis fits any duration of a process step: service, repair, waiting, processing, length of stay.

[`DurationRootCause`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.changeover.DurationRootCause.html#survml.changeover.DurationRootCause) wraps the Cox model of `lifelines` and adds

- one-hot coding of the factors with a chosen reference level,

- likelihood-ratio tests of whole factors and Holm-adjusted Wald tests of the levels,

- the proportional-hazards check (Schoenfeld residuals, Grambsch and Therneau, 1994) with automatic stratification of the factors that violate it,

- expected (median) durations of every level and the excess time over the best level — the potential gain of removing a root cause.

A hazard ratio below one means a *slower* completion, i.e. a longer duration.

Cox regression with factors, tests and excess durations.

## Classes

| [`DurationRootCause`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.changeover.DurationRootCause.html#survml.changeover.DurationRootCause)(factors[, numeric, ...]) | Cox-regression analysis of the factors behind long durations. |
|---|---|
