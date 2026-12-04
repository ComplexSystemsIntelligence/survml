"""
Time-dependent confidences of patient pathways after transplantation
=====================================================================

The EBMT data follow 2279 patients after allogeneic stem cell transplantation
through platelet recovery, acute graft-versus-host disease, relapse and death.
Frequent sequence mining finds the typical pathways; the survival analysis of
the elapsed times turns each rule confidence into a function of time
(Csalódi, Bagyura, Vathy-Fogarassy and Abonyi, 2024), with a bootstrap band.
"""

import survml as sm
from survml import datasets, viz

# %%
# Frequent pathways
# -----------------
# [snippet:fit]
log, end, patients = datasets.load_ebmt4()
model = sm.FrequentSequenceSurvival(min_support=0.03, max_len=4, terminal=["death"]).fit(log, end=end)
print(model.rules_[["sequence", "support", "confidence", "median_elapsed"]].head(10).round(3))
# [/snippet:fit]

# %%
# Confidence as a function of time
# --------------------------------
# The censoring-aware estimate keeps patients whose follow-up ended before
# relapse in the risk set and treats death as a competing event; the
# published estimate multiplies the rule confidence with the distribution of
# the observed delays.
# [snippet:curves]
curves = {}
for rule in [("recovery", "relapse"), ("aGvHD", "relapse")]:
    curves[" → ".join(rule)] = model.confidence_function(rule, grid=range(0, 2001, 10), n_boot=100,
                                                         random_state=0)
support = sm.FrequentSequenceSurvival(0.03, 4, estimator="support").fit(log, end=end)
curves["recovery → relapse (support)"] = support.confidence_function(("recovery", "relapse"),
                                                                     grid=range(0, 2001, 10))
ax = viz.plot_confidence_function(curves)
ax.set_xlabel("days after the antecedent event")
# [/snippet:curves]

# %%
# Does donor–recipient gender mismatch change the timing of relapse?
# -------------------------------------------------------------------
print(model.compare_groups(("recovery", "relapse"), patients["match"]))

# %%
# What follows recovery and acute GvHD?
# -------------------------------------
print(model.predict(["recovery", "aGvHD"], horizon=365).round(3))
