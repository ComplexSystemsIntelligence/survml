import numpy as np
import pandas as pd

from survml import AalenJohansen, FrequentSequenceSurvival, PeriodItemsetSurvival, SequentialRuleSurvival
from survml.patterns import Trace, frequent_itemsets, frequent_sequences, sequential_rules
from survml.simulate import make_event_log, make_period_events


def brute_support(trans, s):
    return np.mean([s <= set(t) for t in trans])


def test_apriori_against_brute_force():
    rng = np.random.default_rng(0)
    trans = [set(np.array(list("abcdef"))[rng.uniform(size=6) < 0.4]) for _ in range(300)]
    fi = frequent_itemsets(trans, 0.05, 3)
    for s, sup in zip(fi["itemset"], fi["support"]):
        assert abs(sup - brute_support(trans, s)) < 1e-12
    from itertools import combinations

    n_brute = sum(brute_support(trans, set(c)) >= 0.05 for k in (1, 2, 3) for c in combinations("abcdef", k))
    assert len(fi) == n_brute


def test_sequences_example_of_thesis():
    # Figure 5.2: <A -> B -> E> is supported by traces 1 and 2 but not 3
    tr = [Trace(1, list("ABCDE"), [7, 10, 19, 20, 22]), Trace(2, list("ABCE"), [7, 12, 15, 16]),
          Trace(3, list("AEB"), [1, 2, 3])]
    fs = frequent_sequences(tr, 0.5, 3)
    sup = dict(zip(fs["sequence"], fs["count"]))
    assert sup[("A", "B", "E")] == 2 and sup[("A", "B", "C")] == 2
    m = FrequentSequenceSurvival(0.5, 3, estimator="support").fit(traces=tr)
    dt = sorted(m.elapsed_times((("A", "B", "C"), 1)))
    assert dt == [8.0, 12.0]  # eq. 5.11 example: 19-7 and 15-7
    assert sorted(m.elapsed_times(("A", "B", "C"))) == [3.0, 9.0]  # eq. 5.6 example


def test_sequential_rule_example_of_thesis():
    tr = [Trace(1, list("ABCDE"), [10, 11, 12, 15, 19]), Trace(2, list("CBADE"), [1, 2, 3, 5, 6]),
          Trace(3, list("ADBCE"), [1, 2, 3, 4, 5])]
    r = sequential_rules(tr, 0.5, 0.1, 3, 2)
    row = r[(r["antecedent"] == frozenset("ABC")) & (r["consequent"] == frozenset("DE"))]
    assert len(row) == 1 and row["count"].iloc[0] == 2
    m = SequentialRuleSurvival(0.5, 0.1, 3, 2, estimator="support").fit(traces=tr)
    assert sorted(m.elapsed_times((set("ABC"), set("DE")))) == [3.0, 7.0]


def test_censored_confidence_is_consistent():
    log, end = make_event_log(4000, p_death=0.0, random_state=0)
    grid = [1, 5, 20]
    cen = FrequentSequenceSurvival(0.05, 2).fit(log, end=end).confidence_function(("A", "B"), grid)
    truth = 0.6 * (1 - np.exp(-np.array(grid) / 5.0))
    assert np.allclose(cen["confidence"], truth, atol=0.03)
    sup = FrequentSequenceSurvival(0.05, 2, estimator="support").fit(log, end=end)
    b = sup.confidence_function(("A", "B"), grid, n_boot=30, random_state=0)
    assert (b["lower"] <= b["confidence"]).all() and (b["confidence"] <= b["upper"]).all()


def test_predictions_prefer_longest_antecedent():
    log, end = make_event_log(1500, random_state=1)
    m = FrequentSequenceSurvival(0.03, 3, terminal=["death"]).fit(log, end=end)
    p = m.predict(["A", "B"], 10)
    assert p.loc[p["predicted"] == "C", "antecedent"].iloc[0] == ("A", "B")


def test_itemset_cif_equals_aalen_johansen():
    ev, out = make_period_events(800, random_state=0)
    ps = PeriodItemsetSurvival(0.03, 3).fit(ev, out, cause_names={1: "dropout", 2: "graduation"})
    b = ps.baseline_cif(1)
    aj = AalenJohansen().fit(out["time"], out["cause"])
    assert np.allclose(b.to_numpy(), aj.predict(b.index.to_numpy(), 1))
    sd = ps.baseline_cif(1, method="sd")
    assert sd.iloc[-1] >= 0 and np.all(np.diff(sd.to_numpy()) >= -1e-12)
    # rule confidences equal counts
    r = ps.rules_.iloc[0]
    assert abs(r["confidence"] - r["count"] / r["antecedent_count"]) < 1e-12
    cif, pat, n = ps.predict_cif({1: {"a", "b"}}, 1)
    assert n >= ps.min_segment and cif.iloc[-1] > b.iloc[-1]


def test_segment_without_pattern_is_population():
    ev, out = make_period_events(300, random_state=3)
    ps = PeriodItemsetSurvival(0.05, 2).fit(ev, out)
    assert len(ps.segment({})) == len(pd.unique(out["subject"]))


def test_weighted_subdistribution_form_equals_cs():
    ev, out = make_period_events(1200, random_state=4)
    rng = np.random.default_rng(1)
    m = rng.uniform(size=len(out)) < 0.3
    out.loc[m, "time"] = np.minimum(out.loc[m, "time"], rng.integers(1, 8, m.sum()))
    out.loc[m, "cause"] = 0
    # competing events in every period: swap causes for some subjects
    sw = rng.uniform(size=len(out)) < 0.2
    out.loc[sw & (out["cause"] == 1), "cause"] = 2
    ps = PeriodItemsetSurvival(0.05, 2).fit(ev, out)
    for c in (1, 2):
        assert np.allclose(ps.baseline_cif(c), ps.baseline_cif(c, "sdw"))
        assert ps.baseline_cif(c, "sd").iloc[-1] <= ps.baseline_cif(c).iloc[-1] + 1e-12
