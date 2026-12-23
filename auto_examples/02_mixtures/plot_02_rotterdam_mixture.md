> The Rotterdam tumour bank holds 2982 primary breast cancer patients with age, tumour size and grade, nodal status, hormone receptors and treatment.

Source: https://complexsystemsintelligence.github.io/survml/auto_examples/02_mixtures/plot_02_rotterdam_mixture.html

# Local survival models of breast cancer patients (Rotterdam)

The Rotterdam tumour bank holds 2982 primary breast cancer patients with age, tumour size and grade, nodal status, hormone receptors and treatment. The cluster-weighted mixture partitions them into local models with their own relapse-free survival and their own operating region: Gaussian membership functions for the continuous variables and level probabilities for the categorical ones. Read as Takagi–Sugeno fuzzy rules they describe *which* patients share *which* prognosis — without a proportional-hazards assumption.

```Python
import numpy as np
import pandas as pd

import survml as sm
from survml import datasets, viz

```

## Data and model selection

```Python
rot = [datasets.load_rotterdam](https://complexsystemsintelligence.github.io/survml/api/generated/survml.datasets.load_rotterdam.html#survml.datasets.load_rotterdam)()
time = rot["rfs_time"] / 365.25
event = rot["rfs_event"]
Xc = [pd.DataFrame](https://pandas.pydata.org/docs/reference/api/pandas.DataFrame.html#pandas.DataFrame)({"age": rot["age"], "log_pgr": [np.log1p](https://numpy.org/doc/stable/reference/generated/numpy.log1p.html#numpy.log1p)(rot["pgr"]), "log_er": [np.log1p](https://numpy.org/doc/stable/reference/generated/numpy.log1p.html#numpy.log1p)(rot["er"])})
Xd = [pd.DataFrame](https://pandas.pydata.org/docs/reference/api/pandas.DataFrame.html#pandas.DataFrame)({"grade": rot["grade"].astype(str), "size": rot["size"],
                   "nodes": [pd.cut](https://pandas.pydata.org/docs/reference/api/pandas.cut.html#pandas.cut)(rot["nodes"], [-1, 0, 3, 100], labels=["0", "1-3", "4+"]).astype(str),
                   "chemo": rot["chemo"].astype(str), "hormon": rot["hormon"].astype(str)})
table, _ = sm.select_n_components(time, event, Xc, Xd, range(1, 7), n_init=3, reg_covar=0.02, random_state=0)
table["bic gain"] = -table["bic"].diff()
print(table[["loglik", "n_parameters", "aic", "bic", "bic gain"]].round(0))

```

```
[survml] downloading https://raw.githubusercontent.com/vincentarelbundock/Rdatasets/master/csv/survival/rotterdam.csv
               loglik  n_parameters      aic      bic  bic gain
n_components
1            -39932.0            18  79899.0  80007.0       NaN
2            -38908.0            37  77889.0  78111.0    1896.0
3            -38161.0            56  76435.0  76771.0    1340.0
4            -37760.0            75  75670.0  76120.0     651.0
5            -37592.0            94  75371.0  75935.0     185.0
6            -37414.0           113  75055.0  75733.0     202.0

```

A fifth of the patients have no progesterone receptor (`log_pgr=0`); the covariance floor `reg_covar=0.02` (2 % of every variance) keeps a cluster from collapsing onto such a point mass. Both criteria keep decreasing, but the gain in BIC drops from 650 to below 200 after four clusters: we keep four, the elbow of the curve.

```Python
model = sm.ClusterWeightedSurvival(4, n_init=5, reg_covar=0.02, random_state=0).fit(time, event, Xc, Xd)
summary = model.summary()
print(summary[["weight", "scale", "shape", "median", "age centre", "log_pgr centre"]].round(2))
for var in ("nodes", "size", "chemo"):
    print(model.discrete_probs_[var].round(2))

```

```
         weight  scale  shape  median  age centre  log_pgr centre
cluster
1          0.27   4.84   0.98    3.32       63.53            2.98
2          0.19   9.70   0.99    6.70       44.52            3.70
3          0.33  13.75   1.19   10.12       55.30            5.02
4          0.20  14.85   0.93   10.00       53.13            1.09
              0    4+   1-3
cluster 1  0.00  0.65  0.35
cluster 2  0.00  0.35  0.65
cluster 3  0.86  0.05  0.09
cluster 4  0.97  0.00  0.03
           <=20  20-50   >50
cluster 1  0.22   0.56  0.22
cluster 2  0.41   0.45  0.13
cluster 3  0.66   0.32  0.02
cluster 4  0.54   0.42  0.04
              0     1
cluster 1  0.99  0.01
cluster 2  0.00  1.00
cluster 3  1.00  0.00
cluster 4  1.00  0.00

```

## Local models

```Python
ax = [viz.plot_mixture](https://complexsystemsintelligence.github.io/survml/api/generated/survml.viz.plot_mixture.html#survml.viz.plot_mixture)(model)
ax.set_xlabel("years since surgery")

```

![plot 02 rotterdam mixture](https://complexsystemsintelligence.github.io/survml/_images/sphx_glr_plot_02_rotterdam_mixture_001.png)

```
Text(0.5, 6.03333333333333, 'years since surgery')

```

## Fuzzy rule antecedents

The Gaussian membership functions show the operating region of every local model in each continuous variable.

```Python
fig = [viz.plot_memberships](https://complexsystemsintelligence.github.io/survml/api/generated/survml.viz.plot_memberships.html#survml.viz.plot_memberships)(model, X=Xc)

```

![age, log_pgr, log_er](https://complexsystemsintelligence.github.io/survml/_images/sphx_glr_plot_02_rotterdam_mixture_002.png)

## Predictions for new patients

Without an observed time the gate gives the cluster probabilities, and the predicted survival is the gated mixture of the local models.

```Python
new = Xc.iloc[:3], Xd.iloc[:3]
print(model.predict_proba(*new).round(3))
print(model.survival_function([2, 5, 10], *new).round(3))

```

```
[[0.    0.    0.942 0.058]
 [0.    0.    0.924 0.076]
 [0.    0.    0.227 0.773]]
[[0.902 0.739 0.505]
 [0.901 0.738 0.504]
 [0.867 0.705 0.501]]

```

**Total running time of the script:** (0 minutes 7.079 seconds)

[Gallery generated by Sphinx-Gallery](https://sphinx-gallery.github.io)
