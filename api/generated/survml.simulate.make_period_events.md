> Subjects with failed items per period and outcomes 1 = dropout, 2 = graduation, 0 = censored. Dropout hazard grows with the number of failures of high-risk subjects; items a and b are failed more often. Returns (events, outcomes).

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.simulate.make_period_events.html

# survml.simulate.make_period_events

survml.simulate.make_period_events(*n=1000*, *n_periods=8*, *items='abcde'*, *random_state=None*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/simulate.html#make_period_events)

Subjects with failed items per period and outcomes 1 = dropout, 2 = graduation, 0 = censored.

Dropout hazard grows with the number of failures of high-risk subjects; items `a` and `b` are failed more often. Returns `(events,outcomes)`.
