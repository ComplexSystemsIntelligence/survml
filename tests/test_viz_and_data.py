import numpy as np
import pytest
from conftest import network_ok
from matplotlib import pyplot as plt

import survml as sm
from survml import viz
from survml.simulate import make_cure, make_event_log, make_period_events, make_type1_censored, make_weibull_mixture


def test_plots_run():
    t, e, Xc, Xd, _ = make_weibull_mixture(400, random_state=0)
    m = sm.ClusterWeightedSurvival(3, n_init=1, random_state=0).fit(t, e, Xc, Xd)
    viz.plot_mixture(m)
    viz.plot_memberships(m)
    viz.plot_km(sm.KaplanMeier().fit(t, e), censor_marks=True)
    viz.plot_cif(sm.AalenJohansen().fit(np.r_[t, t], np.r_[e, 2 * e]), stacked=True)
    log, end = make_event_log(500, random_state=0)
    fs = sm.FrequentSequenceSurvival(0.05, 3).fit(log, end=end)
    viz.plot_confidence_function({"A→B": fs.confidence_function(("A", "B"), n_boot=10, random_state=0)})
    viz.plot_rules(fs.rules_, ("antecedent", "consequent"))
    ev, out = make_period_events(300, random_state=0)
    ps = sm.PeriodItemsetSurvival(0.05, 2).fit(ev, out)
    viz.plot_pattern_cif({"all": ps.baseline_cif(1)})
    tt, ee, z, x, _ = make_cure(400, random_state=0)
    cu = sm.MixtureCure().fit(tt, ee, Z=z[:, None])
    viz.plot_cure(cu, tt, ee)
    X, t2, e2, C, T = make_type1_censored(800, random_state=0)
    cs = sm.ConformalSurvival(random_state=0).fit(X, t2, e2, C)
    viz.plot_lpb(cs.predict(X), t2, true_time=T)
    viz.plot_miscoverage(cs)
    fg = sm.FineGray().fit(X, t2, e2)
    viz.plot_forest(fg.summary_, "shr", "shr lower", "shr upper")
    plt.close("all")


@pytest.mark.skipif(not network_ok(), reason="needs the network (or a filled data cache)")
def test_small_public_loaders():
    from survml import datasets as ds

    r = ds.load_rotterdam()
    assert len(r) == 2982 and {"rfs_time", "rfs_event"} <= set(r.columns)
    log, end, pts = ds.load_ebmt4()
    assert set(log["event"]) == {"recovery", "aGvHD", "relapse", "death"} and len(end) == 2279
    ev, out = ds.pbcseq_periods()
    assert set(out["cause"]) == {0, 1, 2}
    m = ds.load_mgus2()
    assert set(m["event"]) == {0, 1, 2}
