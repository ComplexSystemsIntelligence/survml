> PBC visits as yearly periods for PeriodItemsetSurvival. Returns (events, outcomes): the abnormal findings recorded at visits in every period (subject, period, item), and per patient the last period at risk with cause 1 = death, 2…

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.datasets.pbcseq_periods.html

# survml.datasets.pbcseq_periods

survml.datasets.pbcseq_periods(*period_days=365.25*, *home=None*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/datasets.html#pbcseq_periods)

PBC visits as yearly periods for [`PeriodItemsetSurvival`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.itemsets.PeriodItemsetSurvival.html#survml.itemsets.PeriodItemsetSurvival).

Returns `(events,outcomes)`: the abnormal findings recorded at visits in every period (`subject`, `period`, `item`), and per patient the last period at risk with `cause` 1 = death, 2 = transplant, 0 = censored.

## Examples using `survml.datasets.pbcseq_periods`

!

[Abnormal findings and competing outcomes in liver disease (PBC)](https://complexsystemsintelligence.github.io/survml/auto_examples/03_itemsets/plot_01_pbc_itemsets.html)

Abnormal findings and competing outcomes in liver disease (PBC)
