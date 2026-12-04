"""
Fine–Gray regression and pseudo-observations (MGUS)
===================================================

Which patients with monoclonal gammopathy progress to a plasma cell
malignancy before they die of other causes? The Fine–Gray model gives
subdistribution hazard ratios that act directly on the cumulative incidence
of progression. Regression on jackknife pseudo-observations of the cumulative
incidence at 5, 10 and 20 years answers the same question with a different,
assumption-light estimator.
"""

import numpy as np

import survml as sm
from survml import datasets, viz

# [snippet:fg]
mg = datasets.load_mgus2().dropna(subset=["hgb", "creat", "mspike"])
X = mg[["age", "male", "hgb", "creat", "mspike"]]
fg = sm.FineGray(cause=1).fit(X, mg["etime"], mg["event"])
print(fg.summary_.round(3))
ax = viz.plot_forest(fg.summary_, "shr", "shr lower", "shr upper", xlabel="subdistribution hazard ratio")
# [/snippet:fg]

# %%
# [snippet:pseudo]
po = sm.PseudoRegression("cif", times=[60, 120, 240], cause=1, link="cloglog").fit(X, mg["etime"], mg["event"])
print(po.summary_.round(3))
# [/snippet:pseudo]

# %%
# Predicted cumulative incidence of progression for two M-spike sizes
months = np.linspace(0, 300, 200)
prof = X.median().to_frame().T
low, high = prof.assign(mspike=0.5), prof.assign(mspike=2.0)
ax = viz.plot_survival_curves(months / 12, {"M-spike 0.5 g/dl": fg.predict_cif(low, months)[0],
                                            "M-spike 2.0 g/dl": fg.predict_cif(high, months)[0]},
                              ylabel="cumulative incidence of progression")
ax.set_xlabel("years since diagnosis")
ax.set_ylim(0, 0.3)
