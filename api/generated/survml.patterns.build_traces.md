> Convert an event log (one row per event) into Trace objects. end maps cases to the end of their observation (censoring time); by default it is the time of the last event.

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.patterns.build_traces.html

# survml.patterns.build_traces

survml.patterns.build_traces(*log*, *case='case'*, *event='event'*, *time='time'*, *end=None*, *first_occurrence=False*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/patterns.html#build_traces)

Convert an event log (one row per event) into [`Trace`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.patterns.Trace.html#survml.patterns.Trace) objects.

`end` maps cases to the end of their observation (censoring time); by default it is the time of the last event. Cases that appear in `end` but have no event get an empty trace: they count in the supports (they contain no pattern) but never enter a risk set. `first_occurrence` keeps only the first occurrence of every event in a trace.
