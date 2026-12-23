> Frequent itemsets of triggering events per period, rules to competing outcomes and CIFs. Minimum support of the frequent itemsets in every period (fraction of the subjects at risk in that period).

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.itemsets.PeriodItemsetSurvival.html

# survml.itemsets.PeriodItemsetSurvival

classsurvml.itemsets.PeriodItemsetSurvival(*min_support=0.02*, *max_len=4*, *cumulative=False*, *method='cs'*, *min_segment=10*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/itemsets.html#PeriodItemsetSurvival)

Bases: [`object`](https://docs.python.org/3/builtins/functions.html#object)

Frequent itemsets of triggering events per period, rules to competing outcomes and CIFs.

Parameters:

**min_support**[`float`](https://docs.python.org/3/builtins/functions.html#float)

Minimum support of the frequent itemsets in every period (fraction of the subjects at risk in that period).

**max_len**[`int`](https://docs.python.org/3/builtins/functions.html#int)

Longest itemset (including the consequent event).

**cumulative**[bool](https://docs.python.org/3/builtins/stdtypes.html#bltin-boolean-values)

If `True` a subject’s triggering events accumulate over the periods (e.g. a failed course stays “uncompleted” until it is passed or explicitly removed); otherwise each period has its own events.

**method**{“cs”, “sd”, “sdw”}

Default form of the cumulative incidence functions (see [`discrete_cif()`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.itemsets.discrete_cif.html#survml.itemsets.discrete_cif)).

**min_segment**[`int`](https://docs.python.org/3/builtins/functions.html#int)

Smallest segment for which [`predict_cif()`] reports a curve.

Attributes:

**periods_**[`ndarray`](https://numpy.org/doc/stable/reference/generated/numpy.ndarray.html#numpy.ndarray)

The periods $1..K$.

**at_risk_**[`ndarray`](https://numpy.org/doc/stable/reference/generated/numpy.ndarray.html#numpy.ndarray)

$N_k$.

**events_**`DataFrame`

Consequent events per cause and period.

**itemsets_**[`dict`](https://docs.python.org/3/builtins/stdtypes.html#dict)

`{period:DataFrameoffrequentitemsets}`.

**rules_**`DataFrame`

All rules $X^*(k)\Rightarrow e_c(k)$ with support, confidence, lift and counts.

baseline_cif(*cause*, *method=None*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/itemsets.html#PeriodItemsetSurvival.baseline_cif)

Cumulative incidence of `cause` for the whole population (eqs. 4.10/4.11).

fit(*events*, *outcomes*, *subject='subject'*, *period='period'*, *item='item'*, *time='time'*, *cause='cause'*, *cause_names=None*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/itemsets.html#PeriodItemsetSurvival.fit)

Mine the periods.

Parameters:

**events**`DataFrame`

Triggering events, one row per (subject, period, item).

**outcomes**`DataFrame`

One row per subject: last period at risk (`time`) and `cause` (0 = censored at the end of that period, 1..C = consequent event in that period).

**cause_names**`mapping`, `optional`

Labels of the causes (e.g. `{1:"dropout",2:"graduation"}`).

match(*history*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/itemsets.html#PeriodItemsetSurvival.match)

The longest frequent itemset of every period contained in a subject’s history.

pattern_cif(*pattern*, *cause*, *method=None*, *return_counts=False*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/itemsets.html#PeriodItemsetSurvival.pattern_cif)

CIF of `cause` in the segment supporting a sequence of itemsets (eq. 4.12).

The curve starts at the first period of the pattern; before it the segment is event-free by construction.

predict_cif(*history*, *cause*, *method=None*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/itemsets.html#PeriodItemsetSurvival.predict_cif)

Predicted CIF of `cause` for a subject with triggering events `{period:items}`.

The history is matched to frequent itemsets ([`match()`]); if the segment is smaller than `min_segment`, the constraints of the earliest periods are dropped one by one. Returns `(cif,pattern,segment_size)`.

segment(*pattern*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/itemsets.html#PeriodItemsetSurvival.segment)

Subjects that support every itemset of `pattern` (`{period:itemset}`).

top_rules(*cause*, *n=10*, *min_length=1*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/itemsets.html#PeriodItemsetSurvival.top_rules)

Rules to `cause` with the largest confidence (antecedents of at least `min_length` items).
