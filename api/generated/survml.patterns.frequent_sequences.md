> Frequent sequences of single events (PrefixSpan with earliest embeddings). Minimum fraction of traces that contain the sequence in order. Longest sequence reported.

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.patterns.frequent_sequences.html

# survml.patterns.frequent_sequences

survml.patterns.frequent_sequences(*traces*, *min_support=0.05*, *max_len=4*, *strict=True*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/patterns.html#frequent_sequences)

Frequent sequences of single events (PrefixSpan with earliest embeddings).

Parameters:

**traces**[`list`](https://docs.python.org/3/builtins/stdtypes.html#list)`of`[`Trace`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.patterns.Trace.html#survml.patterns.Trace)

**min_support**[`float`](https://docs.python.org/3/builtins/functions.html#float)

Minimum fraction of traces that contain the sequence in order.

**max_len**[`int`](https://docs.python.org/3/builtins/functions.html#int)

Longest sequence reported.

**strict**[bool](https://docs.python.org/3/builtins/stdtypes.html#bltin-boolean-values)

If `True` consecutive events of a pattern must have strictly increasing times (events with equal times are simultaneous and do not follow each other).

Returns:

`DataFrame`

`sequence` (tuple), `support`, `count`, `length`, `positions` (dict `traceindex→tupleofeventpositions` of the earliest embedding).
