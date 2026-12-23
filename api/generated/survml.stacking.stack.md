> Build the stacked (person-period) data set. Returns (Xs, ys, period, subject): the stacked design (covariates and time encoding), the binary responses, the period index and the subject index of every row.

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.stacking.stack.html

# survml.stacking.stack

survml.stacking.stack(*X*, *time*, *event*, *cuts*, *time_encoding='onehot'*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/stacking.html#stack)

Build the stacked (person-period) data set.

Returns `(Xs,ys,period,subject)`: the stacked design (covariates and time encoding), the binary responses, the period index and the subject index of every row. Subject $i$ is in the risk set of period $k$ if $t_i>c_{k-1}$; it fails in period $k$ if it has an event with $c_{k-1}<t_i\le c_k$.
