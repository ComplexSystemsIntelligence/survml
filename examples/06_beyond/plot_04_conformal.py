"""
Conformal lower bounds of the time to withdrawal (Open University)
==================================================================

Every student of a module presentation is censored at its end, a date known
in advance: Type I censoring. Conformal inference turns any survival model
into a lower prediction bound :math:`\\hat L(\\mathbf x)` such that at least 90 %
of the students stay registered at least until their bound. The adaptive
cut-offs of Gui, Hore, Ren and Barber (2024) calibrate a whole family of
model quantiles; the fixed cut-off of Candès, Lei and Ren (2023) is the
simpler original.
"""

import numpy as np
import pandas as pd

import survml as sm
from survml import datasets, viz

# [snippet:conformal]
w = datasets.oulad_withdrawal("BBB")
# the presentation fixes the end of the module (the censoring time), so it enters the covariates
X = w[["score_first", "credits", "prev_attempts", "imd", "female", "higher_ed"]].join(
    pd.get_dummies(w["code_presentation"], prefix="pres", drop_first=True).astype(float))
rng = np.random.default_rng(0)
test = rng.uniform(size=len(w)) < 0.3
fits = {}
for method in ("adaptive", "fixed"):
    cs = sm.ConformalSurvival(alpha=0.1, method=method, random_state=1)
    cs.fit(X[~test], w["time"][~test], w["event"][~test], w["censor_time"][~test])
    L = cs.predict(X[test])
    t, e, C = (w[c][test].to_numpy() for c in ("time", "event", "censor_time"))
    miss = (e == 1) & (t < L)          # withdrew before the bound
    unknown = (e == 0) & (C < L)       # still registered at the end, which comes before the bound
    print(f"{method:9s} coverage between {1 - np.mean(miss | unknown):.3f} and {1 - np.mean(miss):.3f}, "
          f"median bound {np.median(L):.0f} days")
    fits[method] = (cs, L)
# [/snippet:conformal]

# %%
# [snippet:plot]
cs, L = fits["adaptive"]
ax = viz.plot_miscoverage(cs)
# [/snippet:plot]

# %%
# The fixed cut-off is valid here, with shorter bounds; the adaptive bounds
# are longer and their coverage among the students who withdrew is slightly
# below the target, a reminder that the guarantee of the adaptive method is
# asymptotic and rests on a good model of either the survival or the
# censoring times. Students with a low first-assessment score get short bounds.
ax = viz.plot_lpb(L, w["time"][test], w["event"][test])
ax.set_xlabel("lower prediction bound (days)")
ax.set_ylabel("observed time (days, censored at the end)")
