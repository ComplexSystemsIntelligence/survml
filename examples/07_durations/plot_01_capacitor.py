"""
Root causes of long durations: Cox regression with factors
==========================================================

Ruppert, Csalódi and Abonyi (2021) model machine setup times as survival
times and look for the products and operators that significantly prolong
them. The same analysis on a public reliability test: the lifetimes of 64
glass capacitors tested at two temperatures and four voltages. Which factor
levels shorten the life, and by how much?
"""

import survml as sm
from survml import datasets, viz

# [snippet:fit]
cap = datasets.load_capacitor()
rc = sm.DurationRootCause(["temperature", "voltage"], reference={"temperature": "170C", "voltage": "200V"},
                          min_count=1).fit(cap, "time", "status")
print(rc.summary_[["exp(coef)", "p", "p_holm", "interpretation"]].round(4))
print(rc.factor_tests_.round(4))
print(rc.level_durations("voltage"))
# [/snippet:fit]

# %%
ax = viz.plot_forest(rc.summary_, "exp(coef)", "exp(coef) lower 95%", "exp(coef) upper 95%",
                     xlabel="hazard ratio of failure (>1: shorter life)")
