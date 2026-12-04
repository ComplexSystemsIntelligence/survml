"""
Survival stacking: classifiers as survival models
=================================================

Survival stacking (Craig, Zhong and Tibshirani) turns every risk set into a
block of binary classification rows. Logistic regression then approximates
the Cox model; gradient boosting gives a non-linear survival model. Both are
evaluated on held-out Rotterdam patients with Harrell's and Uno's
concordance, the IPCW Brier score and D-calibration.
"""

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier

import survml as sm
from survml import datasets, viz

# [snippet:stack]
rot = datasets.load_rotterdam()
t = rot["rfs_time"].to_numpy() / 365.25
e = rot["rfs_event"].to_numpy()
X = pd.DataFrame({"age": rot["age"], "size": rot["size_mm"], "nodes": np.log1p(rot["nodes"]),
                  "pgr": np.log1p(rot["pgr"]), "er": np.log1p(rot["er"]), "grade": rot["grade"],
                  "hormon": rot["hormon"], "chemo": rot["chemo"], "meno": rot["meno"]})
idx = np.random.default_rng(0).permutation(len(t))
tr, te = idx[:2000], idx[2000:]
grid = np.linspace(1, 10, 19)
models = {"logistic (≈ Cox)": sm.SurvivalStacking(n_bins=30),
          "gradient boosting": sm.SurvivalStacking(HistGradientBoostingClassifier(
              max_iter=200, learning_rate=0.05, max_leaf_nodes=15), n_bins=30)}
scores = {}
for name, m in models.items():
    m.fit(X.iloc[tr], t[tr], e[tr])
    S = m.predict_survival_function(X.iloc[te], grid)
    risk = m.predict_risk(X.iloc[te], 10)
    scores[name] = sm.brier_score(t[te], e[te], S, grid, t[tr], e[tr])
    print(f"{name:20s} C={sm.concordance_index(t[te], e[te], risk):.3f} "
          f"Uno C={sm.uno_concordance(t[te], e[te], risk, 10, t[tr], e[tr]):.3f} "
          f"IBS={sm.integrated_brier_score(t[te], e[te], S, grid, time_train=t[tr], event_train=e[tr]):.4f}")
km = sm.KaplanMeier().fit(t[tr], e[tr])
scores["Kaplan–Meier (no covariates)"] = sm.brier_score(t[te], e[te], np.tile(km.predict(grid), (len(te), 1)),
                                                        grid, t[tr], e[tr])
ax = viz.plot_brier(grid, scores)
ax.set_xlabel("years")
# [/snippet:stack]
