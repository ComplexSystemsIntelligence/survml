> Lower prediction bounds against the observed (or true) times. Points below the diagonal miss.

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.viz.plot_lpb.html

# survml.viz.plot_lpb

survml.viz.plot_lpb(*lpb*, *time*, *event=None*, *ax=None*, *true_time=None*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/viz.html#plot_lpb)

Lower prediction bounds against the observed (or true) times.

Points below the diagonal miss. With censored observations (`event` = 0) a time below the bound is *unknown* (gray): the subject was still event-free when its observation ended.

## Examples using `survml.viz.plot_lpb`

!

[Conformal lower bounds of the time to withdrawal (Open University)](https://complexsystemsintelligence.github.io/survml/auto_examples/06_beyond/plot_04_conformal.html)

Conformal lower bounds of the time to withdrawal (Open University)
