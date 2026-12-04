"""
A cured fraction after melanoma surgery
=======================================

Of 205 melanoma patients operated in Odense, most never died of melanoma: the
Kaplan–Meier curve levels off. The mixture cure model separates *whether* a
patient is susceptible (logistic incidence) from *when* the susceptible ones
die (Weibull latency).
"""

import survml as sm
from survml import datasets, viz

# [snippet:cure]
mel = datasets.load_melanoma()
cure = sm.MixtureCure().fit(mel["years"], mel["event"], Z=mel[["thickness", "ulcer", "sex"]],
                            X=mel[["thickness", "ulcer"]])
print(cure.summary_.round(3))
print(f"estimated cure fraction: {cure.cure_fraction_:.1%}")
ax = viz.plot_cure(cure, mel["years"], mel["event"])
ax.set_xlabel("years after surgery")
# [/snippet:cure]
