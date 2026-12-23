> Integrated survival analysis and frequent itemset-based association rules (competing risks). The method of Csalódi and Abonyi (2021, Mathematics 9: 463; Csalódi, 2024, ch. 4) follows subjects over discrete periods k=1,…,K.

Source: https://complexsystemsintelligence.github.io/survml/api/itemsets.html

# Itemsets and competing risks

Integrated survival analysis and frequent itemset-based association rules (competing risks).

The method of Csalódi and Abonyi (2021, Mathematics 9: 463; Csalódi, 2024, ch. 4) follows subjects over discrete periods $k=1,\dots,K$. In every period a subject at risk shows a set of *triggering events* (e.g. the courses a student failed) and possibly a *consequent event*: one of the competing outcomes $e_1,\dots,e_C$ (dropout, graduation). Frequent itemset mining in each period finds the relevant combinations of triggering events, and the association rules $X^*_p(k)\Rightarrow e_c(k)$ carry their support and confidence

$$
\mathrm{conf}\bigl(X^*_p(k)\Rightarrow e_c(k)\bigr)=\frac{\mathrm{supp}\,X_p(k)}{\mathrm{supp}\,X^*_p(k)} .
$$

The supports of the consequent events alone give the cumulative incidence functions directly, either from the cause-specific hazards (eq. 4.10)

$$
\mathrm{CIF}^c_{CS}(t_k)=\sum_{f\le k}\mathrm{supp}\,e_c(f)\prod_{f'<f}\Bigl(1-\sum_q\mathrm{supp}\,e_q(f')\Bigr),
$$

which is the discrete-time Aalen–Johansen estimator, or from the subdistribution hazards (eq. 4.11), which keep the subjects of competing events in the risk set. Segmenting the subjects by a *sequence of frequent itemsets*$\langle X_{p_1}(1)\to\dots\to X_{p_k}(k)\rangle$ and repeating the estimate in the segment (eq. 4.12) gives the incidence of an outcome for subjects with a given history of triggering events — the predictive use of the method ([`PeriodItemsetSurvival.predict_cif()`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.itemsets.PeriodItemsetSurvival.html#survml.itemsets.PeriodItemsetSurvival.predict_cif)).

Rules from triggering events to competing outcomes and cumulative incidences.

## Classes

| [`PeriodItemsetSurvival`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.itemsets.PeriodItemsetSurvival.html#survml.itemsets.PeriodItemsetSurvival)([min_support, ...]) | Frequent itemsets of triggering events per period, rules to competing outcomes and CIFs. |
|---|---|

## Functions

| [`discrete_cif`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.itemsets.discrete_cif.html#survml.itemsets.discrete_cif)(at_risk, events, cause[, method]) | Cumulative incidence of `cause`from per-period risk sets and event counts. |
|---|---|
