> Generalized estimating equations on pseudo-observations. E[hatθ_imidmathbf x_i]=g^-1(mathbf x_i^topboldsymbolβ) with an independence working correlation and the sandwich variance.

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.pseudo.PseudoRegression.html

# survml.pseudo.PseudoRegression

classsurvml.pseudo.PseudoRegression(*kind='rmst'*, *times=None*, *tau=None*, *cause=1*, *link='identity'*, *conf_level=0.95*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/pseudo.html#PseudoRegression)

Bases: [`object`](https://docs.python.org/3/builtins/functions.html#object)

Generalized estimating equations on pseudo-observations.

$E[\hat\theta_i\mid\mathbf x_i]=g^{-1}(\mathbf x_i^\top\boldsymbol\beta)$ with an independence working correlation and the sandwich variance. With several evaluation times every time gets its own intercept (`t=<time>` columns) and subjects are the clusters of the sandwich.

Parameters:

**kind**{“survival”, “rmst”, “cif”}

**times**[sequence](https://docs.python.org/3/glossary.html#term-sequence)`of`[`float`](https://docs.python.org/3/builtins/functions.html#float), `optional`

**tau**[`float`](https://docs.python.org/3/builtins/functions.html#float), `optional`

**cause**[`int`](https://docs.python.org/3/builtins/functions.html#int)

**link**{“identity”, “log”, “logit”, “cloglog”}

`"cloglog"` gives a proportional hazards model for survival probabilities, $S=\exp(-e^{\eta})$, and a proportional subdistribution hazards model for cumulative incidences, $F=1-\exp(-e^{\eta})$; `"log"` for RMST gives ratios of restricted means.

**conf_level**[`float`](https://docs.python.org/3/builtins/functions.html#float)

predict(*X*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/pseudo.html#PseudoRegression.predict)

Predicted quantity per subject (and evaluation time).
