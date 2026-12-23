# 8 Root causes of long durations

> The line of research behind this book started on the shop floor: how long does it take to set up a machine for the next product, and why does it sometimes take much longer? This chapter presents the survival analysis of…

Source: https://complexsystemsintelligence.github.io/survml/book/08-root-causes-of-long-durations.html

# 8 Root causes of long durations

The line of research behind this book started on the shop floor: how long does it take to set up a machine for the next product, and why does it sometimes take much longer? This chapter presents the survival analysis of changeover times of Ruppert, Csalódi and Abonyi [[7](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-ruppert2021changeover)]: durations as survival times, Cox regression with the products and operators as factors, significance tests that point to the root causes, the check of the proportional hazards assumption with stratification, and the excess duration of every level. A public accelerated life test of capacitors illustrates the analysis.

## 8.1 Durations as survival times

The single-minute exchange of die (SMED) philosophy of lean manufacturing aims to shorten changeovers to a few minutes [[63](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-shingo1985)]. Improving them needs data: which product changes, which machines, which operators take long, and is the difference systematic or chance? A changeover is a duration from its start to its end, and the end is an event — exactly what survival analysis models (figure [8.1](https://complexsystemsintelligence.github.io/survml/book/08-root-causes-of-long-durations.html#fig:dur:timeline)). The “survival” of a setup is the probability that it is still running after $t$ minutes; a long survival is a loss. Censoring occurs when a setup is interrupted by the end of a shift or a recording gap, and it is handled correctly by the survival estimators while it would bias a mean.

![Figure 8.1. Changeovers as survival times. Every setup is a “life” that ends with the event of completion; a Cox model relates the completion hazard to the prod](https://complexsystemsintelligence.github.io/survml/book/pics/08_durations-tikz-1.svg)Figure 8.1. Changeovers as survival times. Every setup is a “life” that ends with the event of completion; a Cox model relates the completion hazard to the product change and the operator.

## 8.2 Cox regression with factors

With categorical factors — product change, operator, machine, shift — coded by indicators against a reference level, the Cox model (2.10) gives every level a hazard ratio of completion. A ratio below one means a *slower* completion, i.e. a longer duration, than the reference. Three tests read the model:

- the likelihood-ratio test of a whole factor (the model with and without its indicators) says whether the factor matters at all;

- the Wald tests of the levels, adjusted for multiplicity by Holm’s method, say which levels differ from the reference;

- the Schoenfeld residual test [[36](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-grambsch1994)] checks that the effect of a factor is constant in time. A factor that violates the assumption becomes a stratification variable with its own baseline hazard; its effect is then described by the stratified curves rather than by a ratio.

The *excess duration* of a level turns the ratios into the language of the shop floor: the median duration predicted for the level, with the other factors at their reference levels, minus the median of the fastest level. Summed over the occurrences of a level, it is the time that removing the root cause could save.

![Algorithm 8.1. Root causes of long durations](https://complexsystemsintelligence.github.io/survml/book/pics/08_durations-alg-dur.svg)Algorithm 8.1. Root causes of long durations

In a nutshell — Root causes of long durations

A duration is a survival time whose end is the event. Cox regression with categorical factors gives completion hazard ratios; ratios below one point to levels that prolong the process. Factor-level likelihood-ratio tests, Holm-adjusted level tests and the proportional hazards check make the conclusions reliable, and the excess median durations translate them into time to be saved.

## 8.3 A life test of capacitors

The confidential setup records of the original study [[7](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-ruppert2021changeover)] — crimping and wire-cutting machines, products and operators — cannot be shared; the same analysis is shown on a public accelerated life test [[29](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-meeker1998)]. Sixty-four glass capacitors were tested at two temperatures (170 and 180 ° C) and four voltages (200, 250, 300 and 350 V), eight units per combination; 32 failed during the test, the others were censored. Here the event is a failure, so a hazard ratio above one means a *shorter* life.

```
cap = datasets.load_capacitor()
rc = sm.DurationRootCause(["temperature", "voltage"], reference={"temperature": "170C", "voltage": "200V"},
                          min_count=1).fit(cap, "time", "status")
print(rc.summary_[["exp(coef)", "p", "p_holm", "interpretation"]].round(4))
print(rc.factor_tests_.round(4))
print(rc.level_durations("voltage"))
```

Both factors matter: voltage ($\chi^2=15.5$ on 3 degrees of freedom, $p=0.0014$) more than temperature ($\chi^2=5.4$, $p=0.020$). Compared with 200 V, the failure hazard is 3.6 times higher at 250 V and about ten times higher at 300 and 350 V; the higher temperature multiplies it by 2.7 (figure [8.2](https://complexsystemsintelligence.github.io/survml/book/08-root-causes-of-long-durations.html#fig:dur:capacitor)). The level durations show the practical meaning: at 200 V fewer than half of the capacitors failed during the test, so the median life is beyond its end; at 250 V the median is 1087 hours and at 300 or 350 V 690 hours. In a setup analysis the same table lists the products and operators with their excess minutes.

![Figure 8.2. Hazard ratios of failure of the glass capacitors by temperature and voltage (references 170 ° C and 200 V), with 95 % confidence intervals.](https://complexsystemsintelligence.github.io/survml/book/figures/07_durations/plot_01_capacitor_1.svg)Figure 8.2. Hazard ratios of failure of the glass capacitors by temperature and voltage (references 170 ° C and 200 V), with 95 % confidence intervals.

[Open in Colab](https://colab.research.google.com/github/ComplexSystemsIntelligence/survml/blob/gh-pages/notebooks/auto_examples/07_durations/plot_01_capacitor.ipynb)[Example `plot_01_capacitor.py` in the gallery](https://complexsystemsintelligence.github.io/survml/auto_examples/07_durations/plot_01_capacitor.html)

— Practical hints

Choose as reference the level that is most frequent or that the process owner considers standard; the ratios are then deviations from normal practice. Merge rare levels (`min_count`), or use a small ridge penalty (`penalizer`); a level seen five times cannot carry a reliable ratio. When a factor violates proportional hazards — for instance an operator who is fast on simple and slow on complex changes — the stratified curves of that factor tell the story better than a ratio.

Beyond setups, the same reasoning applies to every duration of a process: repair and maintenance times, waiting and service times, lengths of stay, processing times of documents. The integrated methods of the earlier chapters extend it: mixtures of local models (chapter [3](https://complexsystemsintelligence.github.io/survml/book/03-mixtures-of-local-survival-models.html#ch:mixture)) find groups of changeovers with different dynamics without predefined factors, and sequential patterns with time-dependent confidences (chapter [5](https://complexsystemsintelligence.github.io/survml/book/05-sequential-patterns-with-time-dependent.html#ch:sequences)) relate the duration of a step to the events that preceded it.
