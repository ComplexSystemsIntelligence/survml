> Cox-regression analysis of the factors behind long durations. Categorical columns (products, operators, …). Reference level per factor (default: the most frequent level).

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.changeover.DurationRootCause.html

# survml.changeover.DurationRootCause

classsurvml.changeover.DurationRootCause(*factors*, *numeric=()*, *reference=None*, *alpha=0.05*, *stratify_violations=True*, *penalizer=0.0*, *min_count=5*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/changeover.html#DurationRootCause)

Bases: [`object`](https://docs.python.org/3/builtins/functions.html#object)

Cox-regression analysis of the factors behind long durations.

Parameters:

**factors**[sequence](https://docs.python.org/3/glossary.html#term-sequence)`of`[`str`](https://docs.python.org/3/builtins/stdtypes.html#str)

Categorical columns (products, operators, …).

**numeric**[sequence](https://docs.python.org/3/glossary.html#term-sequence)`of`[`str`](https://docs.python.org/3/builtins/stdtypes.html#str), `optional`

Numeric columns.

**reference**[`dict`](https://docs.python.org/3/builtins/stdtypes.html#dict), `optional`

Reference level per factor (default: the most frequent level).

**alpha**[`float`](https://docs.python.org/3/builtins/functions.html#float)

Significance level of the proportional-hazards check.

**stratify_violations**[bool](https://docs.python.org/3/builtins/stdtypes.html#bltin-boolean-values)

Refit with factors that violate the PH assumption as strata.

**penalizer**[`float`](https://docs.python.org/3/builtins/functions.html#float)

Ridge penalty of the Cox fit (helps with rare levels).

**min_count**[`int`](https://docs.python.org/3/builtins/functions.html#int)

Levels with fewer observations are merged into `"other"`.

level_durations(*factor*, *quantile=0.5*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/changeover.html#DurationRootCause.level_durations)

Model-based median (or other quantile) duration of every level of `factor`.

The other covariates are held at the sample means (numeric) and at the reference levels (factors); `excess` is the difference from the fastest level.
