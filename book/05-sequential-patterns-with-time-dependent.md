# 5 Sequential patterns with time-dependent confidences

> Frequent sequences and sequential rules tell what tends to follow a history of events — a diagnosis after another, a complication after a transplantation — but their support and confidence ignore when.

Source: https://complexsystemsintelligence.github.io/survml/book/05-sequential-patterns-with-time-dependent.html

# 5 Sequential patterns with time-dependent confidences

Frequent sequences and sequential rules tell what tends to follow a history of events — a diagnosis after another, a complication after a transplantation — but their support and confidence ignore when. This chapter presents the integrated survival analysis and sequential pattern mining of Csalódi, Bagyura, Vathy-Fogarassy and Abonyi [[5](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-csalodi2024kbs), [6](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-csalodi2024methodsx)], which turns the confidence of a continuation into a function of the elapsed time. We formulate sequence mining with time stamps, derive the time-dependent confidence of a single continuation and of later continuations, extend it to sequential rules between sets of events, and add bootstrap bands and log-rank comparisons. A new estimator handles traces whose observation ended before the continuation could be seen. Case studies on patient pathways after stem cell transplantation and on findings in liver disease close the chapter.

## 5.1 Traces and frequent sequences

Let $E=\{e_1,\dots,e_M\}$ be a set of events — diagnoses, laboratory findings, process steps. A *trace* is the time-ordered list of event–time pairs of one case (a patient, a product), $$
\psi_i=\langle(a_{i,1},\tau_{i,1})\to\dots\to(a_{i,N_i},\tau_{i,N_i})\rangle,\qquad \tau_{i,1}\le\dots\le\tau_{i,N_i},
$$

and every trace has an end of observation $\tau_i^{\mathrm{end}}\ge\tau_{i,N_i}$. A sequence $\alpha=\langle\alpha_1\to\dots\to\alpha_b\rangle$ is contained in a trace, $\alpha\preceq\psi_i$, if its events occur in the trace in this order; its support is the share of the traces that contain it, $$
\tag{5.1}
\operatorname{supp}(\alpha)=\frac{\left\lvert \{\psi\in\Psi:\alpha\preceq\psi\} \right\rvert}{N},
$$

and $\alpha$ is frequent if $\operatorname{supp}(\alpha)\ge\mathit{minsup}$. PrefixSpan [[47](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-pei2004)] grows the frequent sequences depth first from their prefixes; the original studies used CM-SPAM [[48](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-fournier2014cmspam)], which finds the same patterns. `survml` keeps, for every frequent sequence and supporting trace, the *earliest embedding* — the positions of the first occurrences that realize the sequence — because the times of these occurrences are what the survival analysis needs.

Splitting a sequence into an antecedent $\alpha^l=\langle\alpha_1\to\dots\to\alpha_l\rangle$ and the next event gives the confidence of the continuation, $$
\tag{5.2}
\operatorname{conf}(\alpha^l\to\alpha_{l+1})=P(\alpha_{l+1}\mid\alpha^l)=\frac{\operatorname{supp}(\alpha^l\to\alpha_{l+1})}{\operatorname{supp}(\alpha^l)},
$$

and the chain of continuations the cumulative confidence of the whole sequence, $\operatorname{conf}(\alpha)=\operatorname{supp}(\alpha_1)\prod_{f=1}^{b-1}\operatorname{conf}(\alpha^f\to\alpha_{f+1})$, the probability of following the pattern from its first event.

## 5.2 Confidence as a function of time

A confidence of 0.18 for “recovery $\to$ relapse” does not say whether the relapse comes within weeks or years. The time stamps of the earliest embedding give, for every supporting trace, the elapsed time $$
\tag{5.3}
\Delta t_i(\alpha^l\to\alpha_{l+1})=\tau_{i,l+1}-\tau_{i,l},
$$

and the survival function of these times, $S(\alpha^l\to\alpha_{l+1},t)=P(\Delta t>t)$, is estimated by Kaplan–Meier. The time-dependent confidence is the probability that the consequent occurs *within*$t$ after the antecedent [[5](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-csalodi2024kbs)]: $$
\tag{5.4}
\operatorname{conf}(\alpha^l\to\alpha_{l+1},t)=\bigl[1-S(\alpha^l\to\alpha_{l+1},t)\bigr]\operatorname{conf}(\alpha^l\to\alpha_{l+1}),
$$

a non-decreasing function from 0 to the confidence of the rule. For a later continuation the elapsed time runs from the last antecedent event to the event of interest $\alpha_{l+h}$, and the confidences of the intermediate continuations are chained: $$
\tag{5.5}
\operatorname{conf}(\alpha^l\to\dots\Rightarrow\alpha_{l+h},t)=\bigl[1-S(\alpha^l\to\dots\Rightarrow\alpha_{l+h},t)\bigr]\prod_{f=l}^{l+h-1}\operatorname{conf}(\alpha^f\to\alpha_{f+1}).
$$

Figure [5.1](https://complexsystemsintelligence.github.io/survml/book/05-sequential-patterns-with-time-dependent.html#fig:seq:scheme) illustrates the definitions on three traces.

![Figure 5.1. Elapsed times of the continuation \(\langle A\to B\rangle\to C\) . Traces 1 and 2 support \(\langle A\to B\to C\rangle\) with delays 9 and 3 after \](https://complexsystemsintelligence.github.io/survml/book/pics/05_sequences-tikz-1.svg)Figure 5.1. Elapsed times of the continuation $\langle A\to B\rangle\to C$. Traces 1 and 2 support $\langle A\to B\to C\rangle$ with delays 9 and 3 after $B$. Trace 3 contains $\langle A\to B\rangle$ but its observation ends 5.4 units after $B$: the published estimator ignores it, the censoring-aware estimator keeps it in the risk set until its end.

## 5.3 Censored continuations (new)

Equation (5.4) uses the supporting traces only. A trace that contains the antecedent but whose observation ends before the consequent occurs counts against the rule in its confidence — as if the consequent could never come — although it may simply not have happened *yet*. In a cohort with staggered entry, where recent cases are followed for a short time, the confidence and with it the whole curve is biased downwards. The original papers point out that censored samples call for a cumulative incidence estimate [[5](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-csalodi2024kbs)]; `survml` makes this the default (`estimator="censored"`). Every trace that contains the antecedent enters a risk set at the time of its last antecedent event; the consequent is the event of interest; the end of observation censors; events listed as `terminal` (death) compete. The time-dependent confidence is the Aalen–Johansen cumulative incidence of the consequent, $$
\tag{5.6}
\operatorname{conf}(\alpha^l\to\alpha_{l+1},t)=\widehat{\mathrm{CIF}}_{\alpha_{l+1}}(t\mid\alpha^l).
$$

With complete follow-up and no terminal events this is exactly (5.4): the Kaplan–Meier estimate among all antecedent traces, of which a share $\operatorname{conf}$ ever reach the consequent, equals the confidence times the distribution of the delays. Figure [5.2](https://complexsystemsintelligence.github.io/survml/book/05-sequential-patterns-with-time-dependent.html#fig:seq:censoring) shows the difference on simulated traces in which every trace is observed for 5 to 40 time units: the support-based curve levels off at 0.56, the censoring-aware one follows the true curve to its limit 0.6.

![Figure 5.2. Time-dependent confidence of \(A\to B\) in simulated traces with a true confidence of 0.6 and exponential delays, observed for 5 to 40 time units. T](https://complexsystemsintelligence.github.io/survml/book/figures/04_sequences/plot_03_censoring_1.svg)Figure 5.2. Time-dependent confidence of $A\to B$ in simulated traces with a true confidence of 0.6 and exponential delays, observed for 5 to 40 time units. The support-based estimator (5.4) is biased downwards by the traces whose observation ended too early; the censoring-aware estimator (5.6) recovers the truth (dotted). Bands: 95 % bootstrap percentiles.

[Open in Colab](https://colab.research.google.com/github/ComplexSystemsIntelligence/survml/blob/gh-pages/notebooks/auto_examples/04_sequences/plot_03_censoring.ipynb)[Example `plot_03_censoring.py` in the gallery](https://complexsystemsintelligence.github.io/survml/auto_examples/04_sequences/plot_03_censoring.html)

## 5.4 Sequential rules between sets of events

When the vocabulary is large and the events are poorly distributed — 1719 distinct codes in the hospital records of the original study — the exact order of the antecedent events matters less than their joint presence. A *sequential rule*$X\Rightarrow Y$ between disjoint sets of events states that if all events of $X$ occur, in any order, all events of $Y$ follow, in any order [[49](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-fournier2015rulegrowth)]. A trace supports it if $$
\tag{5.7}
X,Y\subseteq\psi_i\quad\text{and}\quad\max_{(x,\tau)\in X}\tau<\min_{(y,\tau)\in Y}\tau,
$$

with support and confidence $\operatorname{conf}(X\Rightarrow Y)=\operatorname{supp}(X\Rightarrow Y)/\operatorname{supp}(X)$. The elapsed time runs from the completion of the antecedent to the completion of the consequent, $\Delta t_i(X\Rightarrow Y)=\max_{Y}\tau-\max_{X}\tau$, and the time-dependent support and confidence follow as before [[6](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-csalodi2024methodsx)]: $$
\tag{5.8}
\begin{aligned}
\operatorname{supp}(X\Rightarrow Y,t)&=\bigl[1-S(X\Rightarrow Y,t)\bigr]\operatorname{supp}(X\Rightarrow Y),\\
\operatorname{conf}(X\Rightarrow Y,t)&=\bigl[1-S(X\Rightarrow Y,t)\bigr]\operatorname{conf}(X\Rightarrow Y).
\end{aligned}
$$

Support is anti-monotone in both sides of a rule, so `survml` grows antecedents and consequents level-wise with pruning, as RuleGrowth does [[49](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-fournier2015rulegrowth)]; the censoring-aware estimator applies unchanged.

##### 5.4.0.0.1 Prediction.

For a case with a set of present events, every rule whose antecedent is contained in it predicts its consequent; consequents already present are dropped, and for the same consequent the rule with the largest antecedent takes precedence, because it uses the most information [[6](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-csalodi2024methodsx)]. The time-dependent confidence at a horizon — five years, one year — ranks the predictions.

## 5.5 Uncertainty and comparisons

The uncertainty of a time-dependent confidence has two sources: the identification of the pattern and the estimation of the delay distribution. The bootstrap captures both [[5](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-csalodi2024kbs)]: $N_B$ traces are drawn with replacement $M_B$ times, the confidence function is recomputed on every draw, and the pointwise percentiles form the band (section [2.8](https://complexsystemsintelligence.github.io/survml/book/02-classical-building-blocks.html#sec:found:bootstrap)). Whether two continuations of the same antecedent unfold at the same pace, or whether subgroups defined by a case attribute (sex, donor–recipient match) differ in timing, is tested by the log-rank test of section [2.6](https://complexsystemsintelligence.github.io/survml/book/02-classical-building-blocks.html#sec:found:logrank); with several comparisons the p-values are adjusted.

![Algorithm 5.1. Time-dependent confidences of sequential patterns](https://complexsystemsintelligence.github.io/survml/book/pics/05_sequences-alg-seq.svg)Algorithm 5.1. Time-dependent confidences of sequential patterns

In a nutshell — Time-dependent confidences

The earliest embedding of a frequent sequence gives the delays of its continuations; their Kaplan–Meier curve times the rule confidence is the probability that the consequent follows within $t$. Later continuations chain the confidences; sequential rules do the same for sets of events. Treating the antecedent traces as a risk set, with the end of observation as censoring and terminal events as competing risks, removes the bias of short follow-up. Bootstrap bands and log-rank tests quantify uncertainty and differences.

## 5.6 Pathways after stem cell transplantation

The European Society for Blood and Marrow Transplantation data follow 2279 patients after allogeneic transplantation through platelet recovery, acute graft-versus-host disease (aGvHD), relapse and death [[27](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-dewreede2011)]; 1218 patients recovered, 1134 had aGvHD, 370 relapsed and 838 died. These are 1947 traces of one to four events and 332 empty traces of patients with no recorded event, which count in the supports but contain no pattern.

```
log, end, patients = datasets.load_ebmt4()
model = sm.FrequentSequenceSurvival(min_support=0.03, max_len=4, terminal=["death"]).fit(log, end=end)
print(model.rules_[["sequence", "support", "confidence", "median_elapsed"]].head(10).round(3))
```

The 12 continuations are dominated by death: 82 % of the patients with a relapse died afterwards (median delay 92 days), and 42 % of those with aGvHD. A relapse followed recovery in 18 % and aGvHD in 14 % of the cases, but slowly: the median delay was 217 and 240 days. Figure [5.3](https://complexsystemsintelligence.github.io/survml/book/05-sequential-patterns-with-time-dependent.html#fig:seq:ebmt) shows the confidence functions of these continuations with bootstrap bands. Within one year after recovery 13 % of the patients relapsed (95 % band 0.11–0.15), within 2000 days 19 % (0.17–0.21). For relapse $\to$ death the support-based curve reaches 0.82 at 2000 days and the censoring-aware one 0.93: many relapsed patients were still alive when their follow-up ended, and treating them as survivors forever understates the lethality of a relapse.

![Figure 5.3. Time-dependent confidence of relapse after platelet recovery and after acute GvHD in 2279 transplanted patients, with 95 % bootstrap bands (censorin](https://complexsystemsintelligence.github.io/survml/book/figures/04_sequences/plot_01_ebmt_sequences_1.svg)Figure 5.3. Time-dependent confidence of relapse after platelet recovery and after acute GvHD in 2279 transplanted patients, with 95 % bootstrap bands (censoring-aware estimator), and the support-based estimate for recovery $\to$ relapse.

[Open in Colab](https://colab.research.google.com/github/ComplexSystemsIntelligence/survml/blob/gh-pages/notebooks/auto_examples/04_sequences/plot_01_ebmt_sequences.ipynb)[Example `plot_01_ebmt_sequences.py` in the gallery](https://complexsystemsintelligence.github.io/survml/auto_examples/04_sequences/plot_01_ebmt_sequences.html)

```
curves = {}
for rule in [("recovery", "relapse"), ("aGvHD", "relapse")]:
    curves[" → ".join(rule)] = model.confidence_function(rule, grid=range(0, 2001, 10), n_boot=100,
                                                         random_state=0)
support = sm.FrequentSequenceSurvival(0.03, 4, estimator="support").fit(log, end=end)
curves["recovery → relapse (support)"] = support.confidence_function(("recovery", "relapse"),
                                                                     grid=range(0, 2001, 10))
ax = viz.plot_confidence_function(curves)
ax.set_xlabel("days after the antecedent event")
```

A donor–recipient gender mismatch does not change the timing of relapse after recovery (log-rank $\chi^2=0.18$, $p=0.67$). For a patient who recovered and then developed aGvHD, the longest matching antecedent predicts death with a confidence of 0.40 and a one-year confidence of 0.26.

## 5.7 Sequential rules of abnormal findings

The PBC visits of section [4.5](https://complexsystemsintelligence.github.io/survml/book/04-frequent-itemsets-and-competing-risks.html#sec:items:pbc) give an event log of the first recording of each abnormal finding, followed by death or transplantation. With a minimum support of 5 %, a minimum confidence of 20 %, at most two antecedent events and one consequent, 153 sequential rules are found; the strongest lead to death, with ascites in the antecedent (confidence 0.72–0.75, median delay about a year).

```
log, end, patients = datasets.load_pbcseq()
model = sm.SequentialRuleSurvival(min_support=0.05, min_confidence=0.2, max_antecedent=2, max_consequent=1,
                                  terminal=["death", "transplant"]).fit(log, end=end)
print(len(model.rules_), "rules")
pred = model.predict({"bilirubin>2", "hepatomegaly"}, horizon=5 * 365.25)
print(pred.round(3))
```

For a patient with high bilirubin and hepatomegaly the rules predict death with a confidence of 0.66 and a five-year confidence of 0.57, followed by oedema (0.30 within five years) and prolonged prothrombin time (0.27). Figure [5.4](https://complexsystemsintelligence.github.io/survml/book/05-sequential-patterns-with-time-dependent.html#fig:seq:pbcrules) lists the strongest rules to death.

![Figure 5.4. The strongest sequential rules from abnormal findings to death in primary biliary cholangitis (confidence).](https://complexsystemsintelligence.github.io/survml/book/figures/04_sequences/plot_02_pbc_rules_1.svg)Figure 5.4. The strongest sequential rules from abnormal findings to death in primary biliary cholangitis (confidence).

[Open in Colab](https://colab.research.google.com/github/ComplexSystemsIntelligence/survml/blob/gh-pages/notebooks/auto_examples/04_sequences/plot_02_pbc_rules.ipynb)[Example `plot_02_pbc_rules.py` in the gallery](https://complexsystemsintelligence.github.io/survml/auto_examples/04_sequences/plot_02_pbc_rules.html)

— Practical hints

Convert time stamps to numbers (days since the first event) and give every case its end of observation; without it the end is the last event, and the censoring-aware estimator becomes the support-based one. Declare the events that end a trace (death) as `terminal`. Events recorded at the same visit are simultaneous: with `strict=True` they never follow each other. Bootstrap bands need a fixed time grid; a few hundred draws suffice for 95 % bands.
