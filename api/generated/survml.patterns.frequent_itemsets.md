> Apriori on a list of transactions (iterables of hashable items). Returns a DataFrame with columns itemset (frozenset), support (fraction) and count, ordered by length and support. The empty itemset is not reported.

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.patterns.frequent_itemsets.html

# survml.patterns.frequent_itemsets

survml.patterns.frequent_itemsets(*transactions*, *min_support=0.05*, *max_len=None*, *items=None*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/patterns.html#frequent_itemsets)

Apriori on a list of transactions (iterables of hashable items).

Returns a DataFrame with columns `itemset` (frozenset), `support` (fraction) and `count`, ordered by length and support. The empty itemset is not reported.
