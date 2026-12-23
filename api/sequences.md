> Integrated survival analysis and sequential pattern mining: time-dependent confidences. Frequent sequences and sequential rules say what tends to follow a history of events; survival analysis says when.

Source: https://complexsystemsintelligence.github.io/survml/api/sequences.html

# Time-dependent confidences

Integrated survival analysis and sequential pattern mining: time-dependent confidences.

Frequent sequences and sequential rules say *what* tends to follow a history of events; survival analysis says *when*. Csalódi, Bagyura, Vathy-Fogarassy and Abonyi (2024, Knowledge-Based Systems 296: 111885) and Csalódi, Bagyura and Abonyi (2024, MethodsX 12: 102535) turn the confidence of a continuation into a function of the elapsed time,

$$
\mathrm{conf}(\alpha^l\to\alpha_{l+1},t)=\bigl[1-S(\alpha^l\to\alpha_{l+1},t)\bigr]\,\mathrm{conf}(\alpha^l\to\alpha_{l+1}),
$$

where $S$ is the Kaplan–Meier curve of the times elapsed between the last event of the antecedent $\alpha^l$ and the consequent event in the supporting traces (eqs. 5.6–5.10). For later continuations the confidences are chained (eq. 5.13), and for sequential rules $X\Rightarrow Y$ between unordered sets the elapsed time runs from the last antecedent to the last consequent event (eqs. 5.16–5.20). Bootstrap resampling of the traces gives pointwise confidence bands, and log-rank tests compare the timing of different continuations or of subgroups.

Addition of survml (new): **censoring-aware confidence functions** (`estimator="censored"`). A trace that shows the antecedent but ends (or is stopped by a terminal event such as death) before the consequent has been observed does not count against the rule in the original estimate. Here every antecedent trace enters the risk set at the time of its last antecedent event; the consequent is the event of interest, the end of observation censors and the listed terminal events compete, so that

$$
\mathrm{conf}(\alpha^l\to\alpha_{l+1},t)=\widehat{\mathrm{CIF}}(t)
$$

(Aalen–Johansen). With complete follow-up and no terminal events this equals the original estimate exactly; its limit is the confidence of the rule.

Frequent sequences and sequential rules with confidence functions.

## Classes

| [`FrequentSequenceSurvival`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.sequences.FrequentSequenceSurvival.html#survml.sequences.FrequentSequenceSurvival)([min_support, ...]) | Frequent sequence mining with time-dependent confidences of event continuations. |
|---|---|
| [`SequentialRuleSurvival`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.sequences.SequentialRuleSurvival.html#survml.sequences.SequentialRuleSurvival)([min_support, ...]) | Sequential rules $X\Rightarrow Y$ with time-dependent support and confidence. |

## Functions

| [`embed`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.sequences.embed.html#survml.sequences.embed)(trace, seq[, strict]) | Positions of the earliest embedding of `seq`in `trace`(`None`if absent). |
|---|---|
