"""
Kaplan–Meier, log-rank and Aalen–Johansen
=========================================

Every integrated method of survml ends in an empirical estimate of a
distribution of times. This example shows the three estimators on two public
cohorts: the Kaplan–Meier curves of the Veterans' Administration lung cancer
trial (standard versus test chemotherapy) with the log-rank test, and the
cumulative incidences of progression and death in the Mayo Clinic MGUS
cohort, where death without progression is a competing risk.
"""

import matplotlib.pyplot as plt

import survml as sm
from survml import datasets, viz

# %%
# Survival curves and the log-rank test
# -------------------------------------
# [snippet:km]
vet = datasets.load_veteran()
fig, ax = plt.subplots(figsize=(6.4, 3.4))
for k, (arm, g) in enumerate(vet.groupby("treatment")):
    km = sm.KaplanMeier().fit(g["time"], g["status"])
    viz.plot_km(km, ax=ax, label=f"{arm} (median {km.median_:.0f} days)", color=["#285780", "#D55E00"][k])
ax.set_xlabel("days since randomization")
res = sm.logrank_test(vet["time"], vet["status"], vet["treatment"])
print(res)
# [/snippet:km]

# %%
# The curves cross: the hazards are not proportional, and the log-rank test,
# which weights all times equally, finds no difference. A Fleming–Harrington
# weighting that emphasizes late differences tells the same story here.
print(sm.logrank_test(vet["time"], vet["status"], vet["treatment"], weighting="fh", p=0, q=1))

# %%
# Cumulative incidence of competing risks
# ---------------------------------------
# One minus the Kaplan–Meier curve of progression, with deaths censored,
# would overestimate the probability of progression: censoring assumes that
# the dead could still progress. The Aalen–Johansen estimator splits the
# all-cause failure probability between the causes.
# [snippet:aj]
mg = datasets.load_mgus2()
aj = sm.AalenJohansen().fit(mg["etime"] / 12, mg["event"])
naive = sm.KaplanMeier().fit(mg["etime"] / 12, mg["event"] == 1)
ax = viz.plot_cif(aj, names={1: "progression (PCM)", 2: "death without progression"})
ax.step(naive.timeline_, 1 - naive.survival_, where="post", color="#8A96A3", ls="--", lw=1,
        label="1 − KM of progression (biased)")
ax.legend(frameon=False, fontsize=8)
ax.set_xlabel("years since diagnosis")
print("CIF of progression at 20 years:", aj.predict([20], 1)[0].round(3),
      " 1-KM:", naive.cdf([20])[0].round(3))
# [/snippet:aj]
