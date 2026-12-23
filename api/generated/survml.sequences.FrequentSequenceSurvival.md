> Frequent sequence mining with time-dependent confidences of event continuations. Minimum support of the frequent sequences. Events of a sequence must follow each other in strictly increasing time.

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.sequences.FrequentSequenceSurvival.html

# survml.sequences.FrequentSequenceSurvival

classsurvml.sequences.FrequentSequenceSurvival(*min_support=0.05*, *max_len=4*, *strict=True*, *estimator='censored'*, *terminal=()*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/sequences.html#FrequentSequenceSurvival)

Bases: `_TimedRules`

Frequent sequence mining with time-dependent confidences of event continuations.

Parameters:

**min_support**[`float`](https://docs.python.org/3/builtins/functions.html#float)

Minimum support of the frequent sequences.

**max_len**[`int`](https://docs.python.org/3/builtins/functions.html#int)

Longest sequence.

**strict**[bool](https://docs.python.org/3/builtins/stdtypes.html#bltin-boolean-values)

Events of a sequence must follow each other in strictly increasing time.

**estimator**{“support”, “censored”}

`"support"` — the published estimate $\mathrm{conf}\cdot(1-S)$ from the supporting traces; `"censored"` — the censoring-aware Aalen–Johansen estimate (new, see the module notes).

**terminal**[iterable](https://docs.python.org/3/glossary.html#term-iterable), `optional`

Events that end a trace and compete with every continuation (e.g. death).

Attributes:

**traces_**[`list`](https://docs.python.org/3/builtins/stdtypes.html#list)`of``Trace`

**sequences_**`DataFrame`

Frequent sequences with support and earliest embeddings.

**rules_**`DataFrame`

Continuations $\alpha^l\to\alpha_{l+1}$: `antecedent`, `consequent`, `support`, `confidence`, `cumulative_confidence` (eq. 5.4 relative to the first event), `count`, `antecedent_count`, `median_elapsed`.

continuations(*antecedent*, *horizons=()*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/sequences.html#FrequentSequenceSurvival.continuations)

All frequent continuations of an antecedent sequence, with confidences at given horizons.

fit(*log=None*, *case='case'*, *event='event'*, *time='time'*, *end=None*, *traces=None*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/sequences.html#FrequentSequenceSurvival.fit)

Mine an event log (one row per event) or a list of traces.

predict(*history*, *horizon*, *top=10*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/sequences.html#FrequentSequenceSurvival.predict)

Next events after a history (ordered events), ranked by confidence within `horizon`.

Every frequent antecedent that is a subsequence of the history and ends with its last event is used; for each predicted event the longest antecedent wins.
