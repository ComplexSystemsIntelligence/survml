> Aalen–Johansen estimator of the cumulative incidence functions. where hat S is the all-cause Kaplan–Meier curve. The cause-specific curves sum to 1-hat S(t).

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.core.AalenJohansen.html

# survml.core.AalenJohansen

classsurvml.core.AalenJohansen[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/core.html#AalenJohansen)

Bases: `_StepCurve`

Aalen–Johansen estimator of the cumulative incidence functions.

For cause $c$,

$$
\widehat{\mathrm{CIF}}_c(t)=\sum_{t_f\le t}\hat S(t_{f-1})\,\frac{m_{c,f}}{N_f},
$$

where $\hat S$ is the all-cause Kaplan–Meier curve. The cause-specific curves sum to $1-\hat S(t)$.

Attributes:

**causes_**[`ndarray`](https://numpy.org/doc/stable/reference/generated/numpy.ndarray.html#numpy.ndarray)

The cause codes found in the data.

**cif_**[`dict`](https://docs.python.org/3/builtins/stdtypes.html#dict)

`{cause:ndarray}` of $\widehat{\mathrm{CIF}}_c(t_f)$.

**survival_**[`ndarray`](https://numpy.org/doc/stable/reference/generated/numpy.ndarray.html#numpy.ndarray)

All-cause survival.
