> Time to withdrawal of the students who started a module presentation (Type I censoring).

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.datasets.oulad_withdrawal.html

# survml.datasets.oulad_withdrawal

survml.datasets.oulad_withdrawal(*modules=None*, *home=None*, *data=None*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/datasets.html#oulad_withdrawal)

Time to withdrawal of the students who started a module presentation (Type I censoring).

One row per registration with `time` (days from the module start to unregistration, or to the end of the presentation), `event` (1 = withdrawal), `censor_time` (the length of the presentation, known for every student), `outcome` (`withdrawn`/`fail`/`pass`) and the student covariates, among them `score_first` (score of the first assessment, 0 if not submitted) and `credits`.

## Examples using `survml.datasets.oulad_withdrawal`

!

[Conformal lower bounds of the time to withdrawal (Open University)](https://complexsystemsintelligence.github.io/survml/auto_examples/06_beyond/plot_04_conformal.html)

Conformal lower bounds of the time to withdrawal (Open University)
