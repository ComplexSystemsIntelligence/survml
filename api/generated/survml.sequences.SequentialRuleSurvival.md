> Sequential rules XRightarrow Y with time-dependent support and confidence. Largest event sets on the two sides. As in FrequentSequenceSurvival. Terminal (competing) events.

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.sequences.SequentialRuleSurvival.html

# survml.sequences.SequentialRuleSurvival

classsurvml.sequences.SequentialRuleSurvival(*min_support=0.01*, *min_confidence=0.1*, *max_antecedent=3*, *max_consequent=2*, *estimator='censored'*, *terminal=()*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/sequences.html#SequentialRuleSurvival)

Bases: `_TimedRules`

Sequential rules $X\Rightarrow Y$ with time-dependent support and confidence.

Parameters:

**min_support, min_confidence**[`float`](https://docs.python.org/3/builtins/functions.html#float)

**max_antecedent, max_consequent**[`int`](https://docs.python.org/3/builtins/functions.html#int)

Largest event sets on the two sides.

**estimator**{“support”, “censored”}

As in [`FrequentSequenceSurvival`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.sequences.FrequentSequenceSurvival.html#survml.sequences.FrequentSequenceSurvival).

**terminal**[iterable](https://docs.python.org/3/glossary.html#term-iterable), `optional`

Terminal (competing) events.

Attributes:

**rules_**`DataFrame`

`antecedent`, `consequent`, `support`, `confidence`, counts and `median_elapsed`.

predict(*events*, *horizon*, *top=10*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/sequences.html#SequentialRuleSurvival.predict)

Predicted consequents for a set of present events (cf. Table 5.6 of the thesis).

Rules whose antecedent is contained in `events` and whose consequent contains none of them are used; for the same consequent the largest antecedent takes precedence.
