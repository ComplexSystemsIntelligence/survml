> Every student of a module presentation is censored at its end, a date known in advance: Type I censoring.

Source: https://complexsystemsintelligence.github.io/survml/auto_examples/06_beyond/plot_04_conformal.html

# Conformal lower bounds of the time to withdrawal (Open University)

Every student of a module presentation is censored at its end, a date known in advance: Type I censoring. Conformal inference turns any survival model into a lower prediction bound $\hat L(\mathbf x)$ such that at least 90 % of the students stay registered at least until their bound. The adaptive cut-offs of Gui, Hore, Ren and Barber (2024) calibrate a whole family of model quantiles; the fixed cut-off of Candès, Lei and Ren (2023) is the simpler original.

```Python
import numpy as np
import pandas as pd

import survml as sm
from survml import datasets, viz
w = [datasets.oulad_withdrawal](https://complexsystemsintelligence.github.io/survml/api/generated/survml.datasets.oulad_withdrawal.html#survml.datasets.oulad_withdrawal)("BBB")
# the presentation fixes the end of the module (the censoring time), so it enters the covariates
X = w[["score_first", "credits", "prev_attempts", "imd", "female", "higher_ed"]].join(
    [pd.get_dummies](https://pandas.pydata.org/docs/reference/api/pandas.get_dummies.html#pandas.get_dummies)(w["code_presentation"], prefix="pres", drop_first=True).astype(float))
rng = [np.random.default_rng](https://numpy.org/doc/stable/reference/random/generator.html#numpy.random.default_rng)(0)
test = rng.uniform(size=len(w)) < 0.3
fits = {}
for method in ("adaptive", "fixed"):
    cs = sm.ConformalSurvival(alpha=0.1, method=method, random_state=1)
    cs.fit(X[~test], w["time"][~test], w["event"][~test], w["censor_time"][~test])
    L = cs.predict(X[test])
    t, e, C = (w[c][test].to_numpy() for c in ("time", "event", "censor_time"))
    miss = (e == 1) & (t < L)          # withdrew before the bound
    unknown = (e == 0) & (C < L)       # still registered at the end, which comes before the bound
    print(f"{method:9s} coverage between {1 - [np.mean](https://numpy.org/doc/stable/reference/generated/numpy.mean.html#numpy.mean)(miss | unknown):.3f} and {1 - [np.mean](https://numpy.org/doc/stable/reference/generated/numpy.mean.html#numpy.mean)(miss):.3f}, "
          f"median bound {[np.median](https://numpy.org/doc/stable/reference/generated/numpy.median.html#numpy.median)(L):.0f} days")
    fits[method] = (cs, L)

```

```
/opt/hostedtoolcache/Python/3.12.16/x64/lib/python3.12/site-packages/sklearn/linear_model/_logistic.py:1556: FutureWarning: 'C' was deprecated in version 1.10 and will be removed in 1.14. Use alpha instead. Note that setting the new parameter alpha=1/C gives the same results as the old C. You can avoid this warning by setting alpha and leaving C to its default.
  warnings.warn(depr_msg, FutureWarning)
adaptive  coverage between 0.679 and 0.881, median bound 135 days
/opt/hostedtoolcache/Python/3.12.16/x64/lib/python3.12/site-packages/sklearn/linear_model/_logistic.py:1556: FutureWarning: 'C' was deprecated in version 1.10 and will be removed in 1.14. Use alpha instead. Note that setting the new parameter alpha=1/C gives the same results as the old C. You can avoid this warning by setting alpha and leaving C to its default.
  warnings.warn(depr_msg, FutureWarning)
/opt/hostedtoolcache/Python/3.12.16/x64/lib/python3.12/site-packages/sklearn/linear_model/_logistic.py:1556: FutureWarning: 'C' was deprecated in version 1.10 and will be removed in 1.14. Use alpha instead. Note that setting the new parameter alpha=1/C gives the same results as the old C. You can avoid this warning by setting alpha and leaving C to its default.
  warnings.warn(depr_msg, FutureWarning)
fixed     coverage between 0.928 and 0.928, median bound 47 days

```

```Python
cs, L = fits["adaptive"]
ax = [viz.plot_miscoverage](https://complexsystemsintelligence.github.io/survml/api/generated/survml.viz.plot_miscoverage.html#survml.viz.plot_miscoverage)(cs)

```

![plot 04 conformal](https://complexsystemsintelligence.github.io/survml/_images/sphx_glr_plot_04_conformal_001.png)

The fixed cut-off is valid here, with shorter bounds; the adaptive bounds are longer and their coverage among the students who withdrew is slightly below the target, a reminder that the guarantee of the adaptive method is asymptotic and rests on a good model of either the survival or the censoring times. Students with a low first-assessment score get short bounds.

```Python
ax = [viz.plot_lpb](https://complexsystemsintelligence.github.io/survml/api/generated/survml.viz.plot_lpb.html#survml.viz.plot_lpb)(L, w["time"][test], w["event"][test])
ax.set_xlabel("lower prediction bound (days)")
ax.set_ylabel("observed time (days, censored at the end)")

```

![plot 04 conformal](https://complexsystemsintelligence.github.io/survml/_images/sphx_glr_plot_04_conformal_002.png)

```
Text(10.222222222222223, 0.5, 'observed time (days, censored at the end)')

```

**Total running time of the script:** (0 minutes 4.317 seconds)

[Gallery generated by Sphinx-Gallery](https://sphinx-gallery.github.io)
