> Cumulative incidence of cause from per-period risk sets and event counts. N_k, subjects at risk at the start of period k. d_q(k), subjects with consequent event q in period k (row q-1 for cause q).

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.itemsets.discrete_cif.html

# survml.itemsets.discrete_cif

survml.itemsets.discrete_cif(*at_risk*, *events*, *cause*, *method='cs'*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/itemsets.html#discrete_cif)

Cumulative incidence of `cause` from per-period risk sets and event counts.

Parameters:

**at_risk**[`ndarray`](https://numpy.org/doc/stable/reference/generated/numpy.ndarray.html#numpy.ndarray), `shape` (K,)

$N_k$, subjects at risk at the start of period $k$.

**events**[`ndarray`](https://numpy.org/doc/stable/reference/generated/numpy.ndarray.html#numpy.ndarray), `shape` (`C`, `K`)

$d_{q}(k)$, subjects with consequent event $q$ in period $k$ (row `q-1` for cause `q`).

**cause**[`int`](https://docs.python.org/3/builtins/functions.html#int)

Cause of interest (1-based).

**method**{“cs”, “sd”, “sdw”}

Cause-specific (Aalen–Johansen, eq. 4.10) or subdistribution (eq. 4.11) form; `"sdw"` (new) is the subdistribution form in which the subjects of competing events stay in the risk set with the inverse-probability-of-censoring weight $\hat G(t_{f-1})/\hat G(t_{f'-1})$ of Fine and Gray. With censoring, `"sd"` keeps them with full weight and underestimates the incidence; `"sdw"` coincides with the cause-specific form.
