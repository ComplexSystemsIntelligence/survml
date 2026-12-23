> Restricted mean survival time and restricted mean time lost. The restricted mean survival time RMST(τ)=int_0^τ S(u),du is the expected event-free time within a horizon τ.

Source: https://complexsystemsintelligence.github.io/survml/api/restricted.html

# Restricted means

Restricted mean survival time and restricted mean time lost.

The restricted mean survival time $\mathrm{RMST}(\tau)=\int_0^\tau S(u)\,du$ is the expected event-free time within a horizon $\tau$. It needs no proportional-hazards assumption and reads in time units, so it is the recommended alternative to the hazard ratio when hazards cross (Royston and Parmar, 2013, BMC Med. Res. Methodol. 13: 152; Uno et al., 2014, J. Clin. Oncol. 32: 2380–2385). The variance of the Kaplan–Meier-based estimate is

$$
\widehat{\mathrm{Var}}=\sum_{t_f\le\tau}\Bigl[\int_{t_f}^{\tau}\hat S(u)\,du\Bigr]^2\frac{m_f}{N_f(N_f-m_f)} .
$$

With competing risks the restricted mean time lost to cause $c$, $\mathrm{RMTL}_c(\tau)=\int_0^\tau F_c(u)\,du$, splits the time lost $\tau-\mathrm{RMST}(\tau)$ by cause (Andersen, 2013, Stat. Med. 32: 5278–5285).

RMST with variance, two-sample tests, restricted mean time lost.

## Classes

| [`RMSTComparison`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.restricted.RMSTComparison.html#survml.restricted.RMSTComparison)(tau, table, difference, ...) | Result of [`rmst_test()`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.restricted.rmst_test.html#survml.restricted.rmst_test). |
|---|---|

## Functions

| [`rmst`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.restricted.rmst.html#survml.restricted.rmst)(time, event, tau[, weights]) | Kaplan–Meier RMST up to `tau`and its standard error: `(rmst,se)`. |
|---|---|
| [`rmst_test`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.restricted.rmst_test.html#survml.restricted.rmst_test)(time, event, group, tau[, conf_level]) | Two-sample comparison of RMST: difference and ratio with Wald confidence intervals. |
| [`rmtl`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.restricted.rmtl.html#survml.restricted.rmtl)(time, event, tau[, cause]) | Restricted mean time lost to `cause`: $\int_0^\tau\widehat{\mathrm{CIF}}_c(u)du$. |
