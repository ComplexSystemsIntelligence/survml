> Risk-set table at the distinct observed times. Columns: time, at_risk (N_f), events (m_f, all causes), censored and one column events_<c> per cause. With weights the counts are sums of weights.

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.core.survival_table.html

# survml.core.survival_table

survml.core.survival_table(*time*, *event=None*, *weights=None*, *entry=None*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/core.html#survival_table)

Risk-set table at the distinct observed times.

Columns: `time`, `at_risk` ($N_f$), `events` ($m_f$, all causes), `censored` and one column `events_<c>` per cause. With weights the counts are sums of weights. `entry` gives delayed-entry times (left truncation): a subject is at risk on `(entry,time]`.
