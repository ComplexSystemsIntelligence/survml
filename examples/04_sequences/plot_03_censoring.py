"""
Censoring and the confidence of a continuation
==============================================

Simulated traces start with ``A`` (70 %); after an exponential delay with mean
5, ``A`` continues with ``B`` with probability 0.6. Every trace is observed for
a uniform time between 5 and 40 units, so many continuations are not yet seen
when the observation ends. The published estimator multiplies the rule
confidence with the distribution of the observed delays; the censoring-aware
estimator of survml keeps the traces whose observation ended in the risk set.
Only the second one recovers the true curve
:math:`0.6\\,(1-e^{-t/5})`.
"""

import numpy as np

import survml as sm
from survml import viz
from survml.simulate import make_event_log

# [snippet:compare]
log, end = make_event_log(4000, p_b=0.6, mean_ab=5.0, p_death=0.0, random_state=0)
grid = np.linspace(0, 40, 161)
curves = {}
for est in ("censored", "support"):
    model = sm.FrequentSequenceSurvival(min_support=0.05, max_len=2, estimator=est).fit(log, end=end)
    curves[f"{est} estimator"] = model.confidence_function(("A", "B"), grid=grid, n_boot=100, random_state=1)
truth = 0.6 * (1 - np.exp(-grid / 5))
for name, c in curves.items():
    print(f"{name:20s}", c.set_index("time").loc[[5.0, 20.0, 40.0], "confidence"].round(3).tolist())
print("truth               ", np.round(0.6 * (1 - np.exp(-np.array([5, 20, 40]) / 5)), 3).tolist())
ax = viz.plot_confidence_function(curves)
ax.plot(grid, truth, color="black", lw=1, ls=":", label="truth")
ax.legend(frameon=False, fontsize=8)
# [/snippet:compare]
