> Sequential rules XRightarrow Y between unordered event sets. A trace supports the rule if every event of X occurs (first occurrence) before every event of Y occurs.

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.patterns.sequential_rules.html

# survml.patterns.sequential_rules

survml.patterns.sequential_rules(*traces*, *min_support=0.01*, *min_confidence=0.1*, *max_antecedent=3*, *max_consequent=2*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/patterns.html#sequential_rules)

Sequential rules $X\Rightarrow Y$ between unordered event sets.

A trace supports the rule if every event of $X$ occurs (first occurrence) before every event of $Y$ occurs. Support is the fraction of supporting traces, confidence $\mathrm{supp}(X\Rightarrow Y)/\mathrm{supp}(X)$. Support is anti-monotone in both sides, so both sides are grown level-wise with pruning.

Returns:

`DataFrame`

`antecedent`, `consequent` (frozensets), `support`, `confidence`, `count`, `antecedent_count`, `supporters` (dict trace index → `(t_X,t_Y)`).
