> OULAD as periods of period_days for PeriodItemsetSurvival. Triggering events of a student in a period are the assessments due in it that were failed (fail:<type><k>, score below pass_mark) or not submitted (missed:<type><k>).

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.datasets.oulad_periods.html

# survml.datasets.oulad_periods

survml.datasets.oulad_periods(*module='BBB'*, *presentation=None*, *period_days=28*, *pass_mark=40.0*, *home=None*, *data=None*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/datasets.html#oulad_periods)

OULAD as periods of `period_days` for [`PeriodItemsetSurvival`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.itemsets.PeriodItemsetSurvival.html#survml.itemsets.PeriodItemsetSurvival).

Triggering events of a student in a period are the assessments due in it that were failed (`fail:<type><k>`, score below `pass_mark`) or not submitted (`missed:<type><k>`). Outcomes: 1 = withdrawal (in the period of unregistration), 2 = fail and 3 = pass at the end of the presentation. Returns `(events,outcomes,cause_names)`.

## Examples using `survml.datasets.oulad_periods`

!

[Missed and failed assessments before withdrawal (Open University)](https://complexsystemsintelligence.github.io/survml/auto_examples/03_itemsets/plot_02_oulad_itemsets.html)

Missed and failed assessments before withdrawal (Open University)
