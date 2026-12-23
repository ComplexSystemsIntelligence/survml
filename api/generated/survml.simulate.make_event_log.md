> Traces starting with A (70 %) or Q; A continues with B with probability p_b after an exponential delay, B with C; death is terminal; administrative censoring.

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.simulate.make_event_log.html

# survml.simulate.make_event_log

survml.simulate.make_event_log(*n=2000*, *p_b=0.6*, *mean_ab=5.0*, *p_c=0.4*, *mean_bc=3.0*, *p_death=0.1*, *follow_up=(5.0,40.0)*, *random_state=None*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/simulate.html#make_event_log)

Traces starting with `A` (70 %) or `Q`; `A` continues with `B` with probability `p_b` after an exponential delay, `B` with `C`; `death` is terminal; administrative censoring.

Returns `(log,end)`; the true confidence of `A→B` within `t` is `p_b·(1−exp(−t/mean_ab))` in the absence of death.

## Examples using `survml.simulate.make_event_log`

!

[Censoring and the confidence of a continuation](https://complexsystemsintelligence.github.io/survml/auto_examples/04_sequences/plot_03_censoring.html)

Censoring and the confidence of a continuation
