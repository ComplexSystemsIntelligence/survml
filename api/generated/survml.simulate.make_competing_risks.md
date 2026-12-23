> Fine and Gray (1999) design: F_1(t|x)=1-[1-p(1-e^-t)]^exp(x^topβ). Returns (X, time, event) with event 0/1/2.

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.simulate.make_competing_risks.html

# survml.simulate.make_competing_risks

survml.simulate.make_competing_risks(*n=1000*, *beta=(0.5,-0.5)*, *p=0.4*, *censor_max=3.0*, *random_state=None*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/simulate.html#make_competing_risks)

Fine and Gray (1999) design: $F_1(t|x)=1-[1-p(1-e^{-t})]^{\exp(x^\top\beta)}$.

Returns `(X,time,event)` with `event` 0/1/2.
