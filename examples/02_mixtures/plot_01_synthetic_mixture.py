"""
Cluster-weighted Weibull mixture on simulated data
==================================================

Three groups of subjects differ both in their survival (Weibull scale 2, 6
and 15, shape 0.8, 2 and 4) and in their covariates (two Gaussian variables
and a categorical one). The expectation–maximization algorithm of Csalódi,
Bagyura and Abonyi (2021) recovers the groups from the joint similarity of
times and covariates, even though a quarter of the times are censored.
"""

import numpy as np

import survml as sm
from survml import viz
from survml.simulate import make_weibull_mixture

# %%
# Fitting the mixture and choosing the number of clusters
# -------------------------------------------------------
# [snippet:fit]
t, e, Xc, Xd, truth = make_weibull_mixture(1500, random_state=0)
table, model = sm.select_n_components(t, e, Xc, Xd, n_components=range(1, 6), criterion="bic",
                                      n_init=3, random_state=1)
print(table.round(1))
print(model.summary().round(2))
# [/snippet:fit]

# %%
# BIC is smallest at the true number of clusters. The local scale and shape
# parameters are close to the simulated ones, and the hard labels agree with
# the true groups:
from itertools import permutations  # noqa: E402

acc = max(np.mean(np.array(p)[model.labels_] == truth) for p in permutations(range(3)))
print(f"agreement with the true groups: {acc:.1%}")

# %%
# Local models and their validation
# ---------------------------------
# Solid lines are the fitted Weibull survival functions, dashed lines the
# Kaplan–Meier curves of the data weighted by the posterior memberships.
# [snippet:plot]
ax = viz.plot_mixture(model)
for rule in model.to_rules():
    print(rule)
# [/snippet:plot]
