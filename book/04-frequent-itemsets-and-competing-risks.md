# 4 Frequent itemsets and competing risks

> When subjects are followed over periods — semesters, years of follow-up, months of a contract — the events of every period tell more than a single covariate vector: which courses a student failed in the second semester, which…

Source: https://complexsystemsintelligence.github.io/survml/book/04-frequent-itemsets-and-competing-risks.html

# 4 Frequent itemsets and competing risks

When subjects are followed over periods — semesters, years of follow-up, months of a contract — the events of every period tell more than a single covariate vector: which courses a student failed in the second semester, which abnormal findings a patient had in the third year. This chapter presents the integrated survival analysis and frequent itemset-based association rule mining of Csalódi and Abonyi [[4](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-csalodi2021dropout)]. It defines triggering and consequent events per period, mines frequent itemsets and association rules from the triggering events to the competing outcomes, derives the cumulative incidence functions directly from the supports and confidences, and estimates them for the subjects who share a sequence of frequent itemsets. Two case studies follow: abnormal findings before death or transplantation in primary biliary cholangitis, and missed assessments before withdrawal in online courses.

## 4.1 Events in periods

Let the follow-up be divided into discrete periods $k=1,\dots,K$. In period $k$ the $N_k$ subjects still at risk show sets of *triggering events* from a vocabulary $E=\{e_1,\dots,e_M\}$: subject $i$ shows $A_i(k)\subseteq E$. A subject’s follow-up ends in a period with one of the competing *consequent events*$e_{c}$, $c=1,\dots,C$ — dropout or graduation, death or transplantation — or it is censored at the end of a period. The consequent event is added to the itemset of the period in which it happens, so that the transaction database of period $k$ is $$
\mathcal A(k)=\bigl\{A_1(k)\cup\{e_{c_1}(k)\},\dots,A_{N_k}(k)\cup\{e_{c_{N_k}}(k)\}\bigr\},
$$

where the consequent part is empty for the subjects who continue (figure [4.1](https://complexsystemsintelligence.github.io/survml/book/04-frequent-itemsets-and-competing-risks.html#fig:items:scheme)). In the original study of student dropout the triggering events were the courses not completed in the semester prescribed by the curriculum, and the consequent events dropout and graduation [[4](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-csalodi2021dropout)]. Triggering events can be read per period or *cumulatively*: an uncompleted course remains a burden until it is passed, a diagnosed condition remains present.

![Figure 4.1. Subjects followed over periods. Coloured boxes are triggering events of a period, red and green boxes the competing consequent events \(e_1\) and \(](https://complexsystemsintelligence.github.io/survml/book/pics/04_itemsets-tikz-1.svg)Figure 4.1. Subjects followed over periods. Coloured boxes are triggering events of a period, red and green boxes the competing consequent events $e_1$ and $e_2$. The itemsets of each period form a transaction database; frequent itemsets, association rules to the consequent events and their supports lead to the cumulative incidence of an outcome for the subjects that share a pattern.

## 4.2 Frequent itemsets and association rules

The support of an itemset $X$ in period $k$ is the share of the subjects at risk whose transaction contains it, $$
\tag{4.1}
\operatorname{supp}X(k)=\frac{\left\lvert \{\xi\in\mathcal A(k):X\subseteq\xi\} \right\rvert}{N_k},
$$

and $X$ is frequent if $\operatorname{supp}X(k)\ge\mathit{minsup}$. The Apriori algorithm [[46](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-agrawal1994)] finds all frequent itemsets level by level, using that every subset of a frequent itemset is frequent. A frequent itemset that contains a consequent event, $X_p(k)=X^*_p(k)\cup\{e_c(k)\}$, defines the association rule $X^*_p(k)\Rightarrow e_c(k)$ from the triggering events to the outcome, with confidence $$
\tag{4.2}
\operatorname{conf}\bigl(X^*_p(k)\Rightarrow e_c(k)\bigr)=P\bigl(e_c(k)\mid X^*_p(k)\bigr)=\frac{\operatorname{supp}X_p(k)}{\operatorname{supp}X^*_p(k)},
$$

the probability that a subject showing the triggering events in period $k$ experiences the outcome in the same period. The lift, the confidence divided by the support of the outcome, says how much the triggering events raise this probability. With an empty antecedent the rule is the outcome itself, and its support is the period hazard of the outcome.

## 4.3 Cumulative incidence from supports

The key observation of the method is that the supports of the consequent events alone determine the cumulative incidence functions. The support of $e_q$ in period $f$ is the discrete cause-specific hazard $\operatorname{supp}e_q(f)=d_q(f)/N_f$, where $d_q(f)$ is the number of subjects with outcome $q$ in period $f$; mining the subjects at risk in every period handles censoring automatically, because a censored subject simply leaves the transaction databases. The all-cause survival and the cause-specific cumulative incidence are $$
\tag{4.3}
\begin{aligned}
S(t_k)&=\prod_{f=1}^{k}\Bigl(1-\sum_{q=1}^{C}\operatorname{supp}e_q(f)\Bigr),\\
\mathrm{CIF}^{c}_{CS}(t_k)&=\sum_{f=1}^{k}\operatorname{supp}e_c(f)\prod_{f'<f}\Bigl(1-\sum_{q}\operatorname{supp}e_q(f')\Bigr),
\end{aligned}
$$

which is exactly the Aalen–Johansen estimator (2.9) in discrete time (the test suite checks the identity). The subdistribution form keeps the subjects of competing events in the risk set, $$
\tag{4.4}
\mathrm{CIF}^{c}_{SD}(t_k)=1-\prod_{f=1}^{k}\Bigl(1-\frac{d_c(f)}{N_f+\sum_{f'<f}\sum_{q\neq c}w_{f,f'}\,d_q(f')}\Bigr).
$$

With $w_{f,f'}\equiv1$ this is the form of the original paper. When there is censoring, full weights keep the subjects of competing events in the risk set longer than they would have been observed and bias the incidence downwards; `survml` also offers the inverse-probability-of-censoring weights $w_{f,f'}=\hat G(t_{f-1})/\hat G(t_{f'-1})$ of Fine and Gray [[14](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-fine1999)] (`method="sdw"`, new), with $\hat G$ the Kaplan–Meier curve of the censoring, which makes (4.4) coincide with (4.3).

## 4.4 Incidence for patterns of events

The baseline incidence treats every subject alike. To estimate the incidence for subjects with characteristic triggering events, a *sequence of frequent itemsets*$\langle X_{p_1}(k_1)\to\dots\to X_{p_r}(k_r)\rangle$ is selected, the data set is segmented into the subjects $D$ that support every itemset of the sequence in its period, and (4.3) or (4.4) is evaluated in the segment, with the supports and confidences of the rules computed in $D$ [[4](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-csalodi2021dropout)]: $$
\begin{gathered}
\tag{4.5}
\mathrm{CIF}^{c}\bigl(t_k\mid X_{p_1}(k_1)\to\dots\to X_{p_r}(k_r)\bigr)\\
=\sum_{f\le k}\frac{d_{c,D}(f)}{N_{f,D}}\prod_{f'<f}\Bigl(1-\sum_q\frac{d_{q,D}(f')}{N_{f',D}}\Bigr).
\end{gathered}
$$

By construction the segment is event-free before the last period of the pattern, except for the outcomes that happen in the periods of the pattern themselves. The estimate is a conditional prediction: *given* the triggering events observed so far, how likely is each outcome, and when?

For a new subject, `predict_cif(history, cause)` matches every period of the subject’s history to the longest frequent itemset of that period contained in it, and evaluates (4.5); if the segment is smaller than `min_segment`, the constraints of the earliest periods are dropped one by one, so that the prediction rests on enough subjects.

![Algorithm 4.1. Itemset-based cumulative incidence of competing risks](https://complexsystemsintelligence.github.io/survml/book/pics/04_itemsets-alg-items.svg)Algorithm 4.1. Itemset-based cumulative incidence of competing risks

In a nutshell — Frequent itemsets and competing risks

Triggering and consequent events per period form one transaction database per period. Frequent itemsets and rules $X^*(k)\Rightarrow e_c(k)$ say which combinations of events precede which outcome; the supports of the outcomes give the cumulative incidence directly — the cause-specific form is the Aalen–Johansen estimator — and evaluating the same formula in the segment of subjects that support a sequence of frequent itemsets predicts the incidence of each competing outcome for a given history.

## 4.5 Abnormal findings in primary biliary cholangitis

The Mayo Clinic follow-up of primary biliary cholangitis recorded clinical and laboratory findings at repeated visits of 312 patients [[28](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-murtaugh1994)]; 140 died and 29 received a liver transplant during up to 15 years. The triggering events of a year are the abnormal findings recorded at its visits — ascites, hepatomegaly, spiders, oedema, bilirubin above 2 mg/dl, albumin below 3.5 g/dl, prothrombin time above 11 s, platelets below 150, histologic stage 4 — and accumulate, because a finding of chronic liver disease does not disappear. The consequent events are death and transplantation.

```
events, outcomes = datasets.pbcseq_periods()
model = sm.PeriodItemsetSurvival(min_support=0.05, max_len=3, cumulative=True)
model.fit(events, outcomes, cause_names={1: "death", 2: "transplant"})
print(model.events_.head())
print(model.top_rules(cause=1, n=8)[["period", "antecedent", "support", "confidence", "lift"]].round(3))
```

The strongest rules to death combine ascites, oedema and high bilirubin: in the first year 40 % of the patients with ascites died, 5.7 times the rate of all patients, and the pair {bilirubin$>$2, oedema} has a confidence of 0.32 in the first, tenth and eleventh years. Figure [4.2](https://complexsystemsintelligence.github.io/survml/book/04-frequent-itemsets-and-competing-risks.html#fig:items:pbc) turns these rules into incidence curves. The baseline incidence of death reaches 0.57 in 15 years; the subdistribution form with full weights gives 0.53, the difference being the downward bias discussed in section [4.3](https://complexsystemsintelligence.github.io/survml/book/04-frequent-itemsets-and-competing-risks.html#sec:items:cif), which the weighted form removes. The 57 patients with high bilirubin and oedema in their first year have a 67 % probability of death within three years and 94 % within ten; patients with low albumin in the first year (187) and those with hepatomegaly followed by spiders (97) are at a moderately increased risk (60 and 62 % in ten years).

![Figure 4.2. Cumulative incidence of death of patients with primary biliary cholangitis: all patients (cause-specific and subdistribution forms) and the segments](https://complexsystemsintelligence.github.io/survml/book/figures/03_itemsets/plot_01_pbc_itemsets_1.svg)Figure 4.2. Cumulative incidence of death of patients with primary biliary cholangitis: all patients (cause-specific and subdistribution forms) and the segments that show a given pattern of abnormal findings in their first (and second) year.

[Open in Colab](https://colab.research.google.com/github/ComplexSystemsIntelligence/survml/blob/gh-pages/notebooks/auto_examples/03_itemsets/plot_01_pbc_itemsets.ipynb)[Example `plot_01_pbc_itemsets.py` in the gallery](https://complexsystemsintelligence.github.io/survml/auto_examples/03_itemsets/plot_01_pbc_itemsets.html)

```
curves = {"all patients (CS)": model.baseline_cif(1), "all patients (SD)": model.baseline_cif(1, "sd")}
for hist in ({1: {"bilirubin>2", "edema"}}, {1: {"albumin<3.5"}}, {1: {"hepatomegaly"}, 2: {"spiders"}}):
    cif, pattern, n = model.predict_cif(hist, cause=1)
    label = " → ".join("{" + ", ".join(sorted(s)) + "}" for s in pattern.values()) + f" (n={n})"
    curves[label] = cif
ax = viz.plot_pattern_cif(curves)
ax.set_xlabel("year of follow-up")
ax.set_ylabel("cumulative incidence of death")
```

## 4.6 Missed assessments in online courses

The Open University Learning Analytics Dataset follows 32 593 registrations of 22 presentations of seven modules [[30](https://complexsystemsintelligence.github.io/survml/book/references.html#bib-kuzilek2017)]. Module BBB, with 6921 students who started a presentation, has tutor-marked (TMA) and computer-marked (CMA) assessments throughout the term. Periods of four weeks play the role of semesters: the triggering events of a period are the assessments due in it that a student missed or failed, and the outcome is withdrawal (in the period of unregistration), failure or a pass at the end. Of the 6921 students 1389 withdrew, 1764 failed and 3768 passed.

```
events, outcomes, names = datasets.oulad_periods("BBB")
model = sm.PeriodItemsetSurvival(min_support=0.003, max_len=3).fit(events, outcomes, cause_names=names)
print(model.events_.sum())
print(model.top_rules(cause=1, n=8)[["period", "antecedent", "support", "confidence", "lift"]].round(3))
```

Missing an assessment is a strong signal of withdrawal in the same period: 16 % of the students who missed the first TMA withdrew within the first four weeks, 2.3 times the rate of all students; missing the fourth TMA raises the risk of withdrawal in the sixth period 4.3 times. Figure [4.3](https://complexsystemsintelligence.github.io/survml/book/04-frequent-itemsets-and-competing-risks.html#fig:items:oulad) compares the incidence of the three outcomes for all students and for the 638 who missed the first TMA. Their risk of withdrawal doubles (0.39 against 0.20 at the end of the term), but the larger change is elsewhere: 56 % of them fail and only 5 % pass, against 25 and 54 % of all students. Many students who stop working do not formally withdraw; a competing-risks view separates these outcomes, which a binary dropout model would merge.

![Figure 4.3. Cumulative incidence of withdrawal, failure and pass in module BBB of the Open University: all students (solid) and the students who missed the firs](https://complexsystemsintelligence.github.io/survml/book/figures/03_itemsets/plot_02_oulad_itemsets_1.svg)Figure 4.3. Cumulative incidence of withdrawal, failure and pass in module BBB of the Open University: all students (solid) and the students who missed the first tutor-marked assessment (dashed). The failures and passes happen at the end of the term.

[Open in Colab](https://colab.research.google.com/github/ComplexSystemsIntelligence/survml/blob/gh-pages/notebooks/auto_examples/03_itemsets/plot_02_oulad_itemsets.ipynb)[Example `plot_02_oulad_itemsets.py` in the gallery](https://complexsystemsintelligence.github.io/survml/auto_examples/03_itemsets/plot_02_oulad_itemsets.html)

```
history = {1: {"missed:TMA1"}}
curves = {}
for cause, name in names.items():
    curves[f"{name}: all"] = model.baseline_cif(cause)
    curves[f"{name}: missed TMA1"] = model.predict_cif(history, cause)[0]
ax = viz.plot_pattern_cif(curves, colors=["#285780", "#285780", "#D55E00", "#D55E00", "#009E73", "#009E73"])
for line in ax.get_lines()[1::2]:
    line.set_linestyle("--")
ax.legend(frameon=False, fontsize=7, ncol=3)
ax.set_xlabel("period of four weeks")
```

— Practical hints

Choose the periods so that the triggering events of a period can precede the outcome of the same period (assessments due before the end of the four weeks, findings of the year’s visits). With rare outcomes the minimum support must be small — of the order of the outcome’s period hazard — for rules to the outcome to appear. Patterns that define small segments give unstable curves; `min_segment` and the counts returned by `pattern_cif(..., return_counts=True)` keep this visible.
