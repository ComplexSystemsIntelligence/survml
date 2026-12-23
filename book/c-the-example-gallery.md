# C The example gallery

> Every method of the toolbox has at least one runnable example script. The scripts load public data (or simulate data with a known truth) and explain the method and its result in their comments.

Source: https://complexsystemsintelligence.github.io/survml/book/c-the-example-gallery.html

# C The example gallery

Every method of the toolbox has at least one runnable example script. The scripts load public data (or simulate data with a known truth) and explain the method and its result in their comments. The same scripts produce the gallery of the online documentation, the Jupyter notebooks, and every computed figure and code listing of this book. The tables below list them by folder of `examples/`, with the first figure of the book that each script produced.

## Classical building blocks

Folder `examples/01_basics/`. The methods are described in chapter [2](https://complexsystemsintelligence.github.io/survml/book/02-classical-building-blocks.html#ch:found).

| Script | Topic | Figure |
|---|---|---|
| `plot_01_kaplan_meier.py` | Kaplan–Meier, log-rank and Aalen–Johansen | [2.2](https://complexsystemsintelligence.github.io/survml/book/02-classical-building-blocks.html#fig:found:aj) |

## Mixtures of local survival models and fuzzy rules

Folder `examples/02_mixtures/`. The methods are described in chapter [3](https://complexsystemsintelligence.github.io/survml/book/03-mixtures-of-local-survival-models.html#ch:mixture).

lll Script & Topic & Figure
`plot_01_synthetic_mixture.py` & Cluster-weighted Weibull mixture on simulated data & [3.1](https://complexsystemsintelligence.github.io/survml/book/03-mixtures-of-local-survival-models.html#fig:mix:synthetic)`plot_02_rotterdam_mixture.py` & Local survival models of breast cancer patients (Rotterdam) & [3.2](https://complexsystemsintelligence.github.io/survml/book/03-mixtures-of-local-survival-models.html#fig:mix:rotterdam)

## Frequent itemsets and competing risks

Folder `examples/03_itemsets/`. The methods are described in chapter [4](https://complexsystemsintelligence.github.io/survml/book/04-frequent-itemsets-and-competing-risks.html#ch:itemsets).

lll Script & Topic & Figure
`plot_01_pbc_itemsets.py` & Abnormal findings and competing outcomes in liver disease (PBC) & [4.2](https://complexsystemsintelligence.github.io/survml/book/04-frequent-itemsets-and-competing-risks.html#fig:items:pbc)`plot_02_oulad_itemsets.py` & Missed and failed assessments before withdrawal (Open University) & [4.3](https://complexsystemsintelligence.github.io/survml/book/04-frequent-itemsets-and-competing-risks.html#fig:items:oulad)

## Sequential patterns with time-dependent confidences

Folder `examples/04_sequences/`. The methods are described in chapter [5](https://complexsystemsintelligence.github.io/survml/book/05-sequential-patterns-with-time-dependent.html#ch:sequences).

lll Script & Topic & Figure
`plot_01_ebmt_sequences.py` & Time-dependent confidences of patient pathways after transplantation & [5.3](https://complexsystemsintelligence.github.io/survml/book/05-sequential-patterns-with-time-dependent.html#fig:seq:ebmt)`plot_02_pbc_rules.py` & Sequential rules of abnormal findings (PBC) & [5.4](https://complexsystemsintelligence.github.io/survml/book/05-sequential-patterns-with-time-dependent.html#fig:seq:pbcrules)`plot_03_censoring.py` & Censoring and the confidence of a continuation & [5.2](https://complexsystemsintelligence.github.io/survml/book/05-sequential-patterns-with-time-dependent.html#fig:seq:censoring)

## Competing-risks regression

Folder `examples/05_competing/`. The methods are described in chapter [6](https://complexsystemsintelligence.github.io/survml/book/06-competing-risks-regression.html#ch:competing).

| Script | Topic | Figure |
|---|---|---|
| `plot_01_mgus_fine_gray.py` | Fine–Gray regression and pseudo-observations (MGUS) | [6.1](https://complexsystemsintelligence.github.io/survml/book/06-competing-risks-regression.html#fig:comp:fg) |

## Beyond the classical toolbox

Folder `examples/06_beyond/`. The methods are described in chapter [7](https://complexsystemsintelligence.github.io/survml/book/07-beyond-the-classical-toolbox.html#ch:beyond).

lll Script & Topic & Figure
`plot_01_rmst.py` & Restricted mean survival time when hazards cross & [7.1](https://complexsystemsintelligence.github.io/survml/book/07-beyond-the-classical-toolbox.html#fig:beyond:rmst)`plot_02_cure.py` & A cured fraction after melanoma surgery & [7.2](https://complexsystemsintelligence.github.io/survml/book/07-beyond-the-classical-toolbox.html#fig:beyond:cure)`plot_03_stacking.py` & Survival stacking: classifiers as survival models & [7.4](https://complexsystemsintelligence.github.io/survml/book/07-beyond-the-classical-toolbox.html#fig:beyond:brier)`plot_04_conformal.py` & Conformal lower bounds of the time to withdrawal (Open University) & [7.5](https://complexsystemsintelligence.github.io/survml/book/07-beyond-the-classical-toolbox.html#fig:beyond:alphahat)

## Root causes of long durations

Folder `examples/07_durations/`. The methods are described in chapter [8](https://complexsystemsintelligence.github.io/survml/book/08-root-causes-of-long-durations.html#ch:durations).

| Script | Topic | Figure |
|---|---|---|
| `plot_01_capacitor.py` | Root causes of long durations: Cox regression with factors | [8.2](https://complexsystemsintelligence.github.io/survml/book/08-root-causes-of-long-durations.html#fig:dur:capacitor) |
