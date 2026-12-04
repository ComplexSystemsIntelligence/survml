"""
Abnormal findings and competing outcomes in liver disease (PBC)
===============================================================

The Mayo Clinic PBC follow-up records laboratory and clinical findings at
repeated visits. In every year of follow-up the frequent combinations of
abnormal findings are mined, and association rules connect them to the two
competing outcomes, death and liver transplantation (Csalódi and Abonyi,
2021). The supports of the outcomes give the cumulative incidence functions
directly, and the segment of patients that shows a given pattern of findings
gets its own incidence curve.
"""

import survml as sm
from survml import datasets, viz

# %%
# Mining the yearly itemsets
# --------------------------
# [snippet:fit]
events, outcomes = datasets.pbcseq_periods()
model = sm.PeriodItemsetSurvival(min_support=0.05, max_len=3, cumulative=True)
model.fit(events, outcomes, cause_names={1: "death", 2: "transplant"})
print(model.events_.head())
print(model.top_rules(cause=1, n=8)[["period", "antecedent", "support", "confidence", "lift"]].round(3))
# [/snippet:fit]

# %%
# Baseline and pattern-specific incidences
# ----------------------------------------
# The cause-specific form of the baseline is the discrete-time Aalen–Johansen
# estimator; the subdistribution form keeps transplanted patients in the risk
# set.
# [snippet:cif]
curves = {"all patients (CS)": model.baseline_cif(1), "all patients (SD)": model.baseline_cif(1, "sd")}
for hist in ({1: {"bilirubin>2", "edema"}}, {1: {"albumin<3.5"}}, {1: {"hepatomegaly"}, 2: {"spiders"}}):
    cif, pattern, n = model.predict_cif(hist, cause=1)
    label = " → ".join("{" + ", ".join(sorted(s)) + "}" for s in pattern.values()) + f" (n={n})"
    curves[label] = cif
ax = viz.plot_pattern_cif(curves)
ax.set_xlabel("year of follow-up")
ax.set_ylabel("cumulative incidence of death")
# [/snippet:cif]
