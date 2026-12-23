> Pattern-mining primitives: frequent itemsets, frequent sequences and sequential rules. Small, dependency-free implementations used by the integrated methods of survml.itemsets and survml.sequences:

Source: https://complexsystemsintelligence.github.io/survml/api/patterns.html

# Pattern mining

Pattern-mining primitives: frequent itemsets, frequent sequences and sequential rules.

Small, dependency-free implementations used by the integrated methods of [`survml.itemsets`](https://complexsystemsintelligence.github.io/survml/api/itemsets.html#module-survml.itemsets) and [`survml.sequences`](https://complexsystemsintelligence.github.io/survml/api/sequences.html#module-survml.sequences):

- [`frequent_itemsets()`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.patterns.frequent_itemsets.html#survml.patterns.frequent_itemsets) — level-wise Apriori (Agrawal and Srikant, 1994) on a Boolean transaction matrix;

- [`frequent_sequences()`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.patterns.frequent_sequences.html#survml.patterns.frequent_sequences) — PrefixSpan-style depth-first growth of frequent sequences of single events (Pei et al., 2004) with the *earliest* embedding of every pattern in every trace, which also gives the occurrence times of its events;

- [`sequential_rules()`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.patterns.sequential_rules.html#survml.patterns.sequential_rules) — rules $X\Rightarrow Y$ between unordered sets of events, every event of $X$ before every event of $Y$ (the rule type of RuleGrowth, Fournier-Viger et al., 2015), enumerated with anti-monotone support pruning.

Support is the *fraction* of transactions (traces) that contain the pattern.

Frequent itemsets, frequent sequences with time stamps, sequential rules.

## Classes

| [`Trace`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.patterns.Trace.html#survml.patterns.Trace)(case, events, times[, end]) | One case: its events in time order and the end of its observation. |
|---|---|

## Functions

| [`frequent_itemsets`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.patterns.frequent_itemsets.html#survml.patterns.frequent_itemsets)(transactions[, ...]) | Apriori on a list of transactions (iterables of hashable items). |
|---|---|
| [`frequent_sequences`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.patterns.frequent_sequences.html#survml.patterns.frequent_sequences)(traces[, min_support, ...]) | Frequent sequences of single events (PrefixSpan with earliest embeddings). |
| [`sequential_rules`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.patterns.sequential_rules.html#survml.patterns.sequential_rules)(traces[, min_support, ...]) | Sequential rules $X\Rightarrow Y$ between unordered event sets. |
| [`build_traces`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.patterns.build_traces.html#survml.patterns.build_traces)(log[, case, event, time, end, ...]) | Convert an event log (one row per event) into [`Trace`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.patterns.Trace.html#survml.patterns.Trace) objects. |
