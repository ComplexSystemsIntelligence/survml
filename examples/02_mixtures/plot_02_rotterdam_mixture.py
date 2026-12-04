"""
Local survival models of breast cancer patients (Rotterdam)
===========================================================

The Rotterdam tumour bank holds 2982 primary breast cancer patients with age,
tumour size and grade, nodal status, hormone receptors and treatment. The
cluster-weighted mixture partitions them into local models with their own
relapse-free survival and their own operating region: Gaussian membership
functions for the continuous variables and level probabilities for the
categorical ones. Read as Takagi–Sugeno fuzzy rules they describe *which*
patients share *which* prognosis — without a proportional-hazards assumption.
"""

import numpy as np
import pandas as pd

import survml as sm
from survml import datasets, viz

# %%
# Data and model selection
# ------------------------
# [snippet:data]
rot = datasets.load_rotterdam()
time = rot["rfs_time"] / 365.25
event = rot["rfs_event"]
Xc = pd.DataFrame({"age": rot["age"], "log_pgr": np.log1p(rot["pgr"]), "log_er": np.log1p(rot["er"])})
Xd = pd.DataFrame({"grade": rot["grade"].astype(str), "size": rot["size"],
                   "nodes": pd.cut(rot["nodes"], [-1, 0, 3, 100], labels=["0", "1-3", "4+"]).astype(str),
                   "chemo": rot["chemo"].astype(str), "hormon": rot["hormon"].astype(str)})
table, _ = sm.select_n_components(time, event, Xc, Xd, range(1, 7), n_init=3, reg_covar=0.02, random_state=0)
table["bic gain"] = -table["bic"].diff()
print(table[["loglik", "n_parameters", "aic", "bic", "bic gain"]].round(0))
# [/snippet:data]

# %%
# A fifth of the patients have no progesterone receptor (``log_pgr = 0``); the
# covariance floor ``reg_covar=0.02`` (2 % of every variance) keeps a cluster
# from collapsing onto such a point mass. Both criteria keep decreasing, but
# the gain in BIC drops from 650 to below 200 after four clusters: we keep
# four, the elbow of the curve.
# [snippet:fit]
model = sm.ClusterWeightedSurvival(4, n_init=5, reg_covar=0.02, random_state=0).fit(time, event, Xc, Xd)
summary = model.summary()
print(summary[["weight", "scale", "shape", "median", "age centre", "log_pgr centre"]].round(2))
for var in ("nodes", "size", "chemo"):
    print(model.discrete_probs_[var].round(2))
# [/snippet:fit]

# %%
# Local models
# ------------
# [snippet:plot]
ax = viz.plot_mixture(model)
ax.set_xlabel("years since surgery")
# [/snippet:plot]

# %%
# Fuzzy rule antecedents
# ----------------------
# The Gaussian membership functions show the operating region of every local
# model in each continuous variable.
fig = viz.plot_memberships(model, X=Xc)

# %%
# Predictions for new patients
# ----------------------------
# Without an observed time the gate gives the cluster probabilities, and the
# predicted survival is the gated mixture of the local models.
new = Xc.iloc[:3], Xd.iloc[:3]
print(model.predict_proba(*new).round(3))
print(model.survival_function([2, 5, 10], *new).round(3))
