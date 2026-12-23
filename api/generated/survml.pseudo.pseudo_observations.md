> Jackknife pseudo-observations. S(t) at times, int_0^τ S(u)du, or the cumulative incidence of cause at times (Aalen–Johansen). Evaluation times (survival and cif).

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.pseudo.pseudo_observations.html

# survml.pseudo.pseudo_observations

survml.pseudo.pseudo_observations(*time*, *event*, *kind='survival'*, *times=None*, *tau=None*, *cause=1*, *n_grid=400*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/pseudo.html#pseudo_observations)

Jackknife pseudo-observations.

Parameters:

**kind**{“survival”, “rmst”, “cif”}

$S(t)$ at `times`, $\int_0^\tau S(u)du$, or the cumulative incidence of `cause` at `times` (Aalen–Johansen).

**times**[sequence](https://docs.python.org/3/glossary.html#term-sequence)`of`[`float`](https://docs.python.org/3/builtins/functions.html#float)

Evaluation times (`survival` and `cif`).

**tau**[`float`](https://docs.python.org/3/builtins/functions.html#float)

Restriction time of `rmst`.

Returns:

[`ndarray`](https://numpy.org/doc/stable/reference/generated/numpy.ndarray.html#numpy.ndarray)

Shape (n, len(times)) for `survival` and `cif`, (n,) for `rmst`.
