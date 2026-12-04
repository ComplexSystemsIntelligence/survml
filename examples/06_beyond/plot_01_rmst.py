"""
Restricted mean survival time when hazards cross
================================================

In the veterans' trial the survival curves of the two arms cross. The
restricted mean survival time — the area under the curve up to a horizon —
summarizes the difference in days without assuming proportional hazards.
"""

import numpy as np

import survml as sm
from survml import datasets, viz

# [snippet:rmst]
vet = datasets.load_veteran()
for tau in (90, 180, 365):
    print(sm.rmst_test(vet["time"], vet["status"], vet["treatment"], tau))
reg = sm.PseudoRegression("rmst", tau=365).fit(
    vet[["karno", "age"]].assign(test=(vet["treatment"] == "test").astype(int)), vet["time"], vet["status"])
print(reg.summary_.round(2))
# [/snippet:rmst]

# %%
ax = None
for k, (arm, g) in enumerate(vet.groupby("treatment")):
    km = sm.KaplanMeier().fit(g["time"], g["status"])
    ax = viz.plot_km(km, ax=ax, label=f"{arm}: RMST(365) = {km.rmst(365):.0f} days", ci=False,
                     color=["#285780", "#D55E00"][k])
    x = np.r_[0, km.timeline_[km.timeline_ < 365], 365]
    ax.fill_between(x, np.r_[1, km.survival_[km.timeline_ < 365], km.predict(365)], step="post",
                    color=["#285780", "#D55E00"][k], alpha=0.08)
ax.axvline(365, color="#8A96A3", lw=0.8, ls=":")
