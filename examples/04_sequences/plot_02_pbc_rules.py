"""
Sequential rules of abnormal findings (PBC)
===========================================

Sequential rules :math:`X\\Rightarrow Y` connect *sets* of findings that occur
in any order to sets that follow them (Csalódi, Bagyura and Abonyi, 2024,
MethodsX). For a patient with given findings, the rules whose antecedent is
present predict the next findings and death, with their probability within
five years.
"""

import survml as sm
from survml import datasets, viz

# [snippet:fit]
log, end, patients = datasets.load_pbcseq()
model = sm.SequentialRuleSurvival(min_support=0.05, min_confidence=0.2, max_antecedent=2, max_consequent=1,
                                  terminal=["death", "transplant"]).fit(log, end=end)
print(len(model.rules_), "rules")
pred = model.predict({"bilirubin>2", "hepatomegaly"}, horizon=5 * 365.25)
print(pred.round(3))
# [/snippet:fit]

# %%
# [snippet:plot]
ax = viz.plot_rules(model.rules_[model.rules_["consequent"] == frozenset({"death"})], top=12)
ax.set_title("strongest rules to death", fontsize=9)
# [/snippet:plot]
