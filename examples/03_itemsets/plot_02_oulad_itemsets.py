"""
Missed and failed assessments before withdrawal (Open University)
=================================================================

The Open University Learning Analytics Dataset follows students of online
modules. Periods of four weeks play the role of semesters: in each period the
assessments a student missed or failed are the triggering events, and the
outcome at the end is withdrawal, failure or a pass. This is the setting of
the course-failure analysis of student dropout of Csalódi and Abonyi (2021),
on public data.
"""

import survml as sm
from survml import datasets, viz

# %%
# Periods, triggering events and outcomes
# ---------------------------------------
# [snippet:fit]
events, outcomes, names = datasets.oulad_periods("BBB")
model = sm.PeriodItemsetSurvival(min_support=0.003, max_len=3).fit(events, outcomes, cause_names=names)
print(model.events_.sum())
print(model.top_rules(cause=1, n=8)[["period", "antecedent", "support", "confidence", "lift"]].round(3))
# [/snippet:fit]

# %%
# Withdrawal, failure and pass for students with missed assessments
# -----------------------------------------------------------------
# [snippet:cif]
history = {1: {"missed:TMA1"}}
curves = {}
for cause, name in names.items():
    curves[f"{name}: all"] = model.baseline_cif(cause)
    curves[f"{name}: missed TMA1"] = model.predict_cif(history, cause)[0]
ax = viz.plot_pattern_cif(curves, colors=["#285780", "#285780", "#D55E00", "#D55E00", "#009E73", "#009E73"])
for line in ax.get_lines()[1::2]:
    line.set_linestyle("--")
ax.legend(frameon=False, fontsize=7, ncol=3)
ax.set_xlabel("period of four weeks")
# [/snippet:cif]
