import numpy as np
import pandas as pd
import pytest

import survml as sm
from survml.simulate import make_competing_risks, make_cure, make_type1_censored


def test_fine_gray_unbiased_and_matches_aj():
    B = []
    for s in range(30):
        X, t, e = make_competing_risks(600, random_state=100 + s)
        B.append(sm.FineGray().fit(X, t, e).coef_)
    assert np.allclose(np.mean(B, 0), [0.5, -0.5], atol=0.05)
    X, t, e = make_competing_risks(800, random_state=1)
    m = sm.FineGray().fit(X, t, e)
    assert m.summary_["p"].max() < 1e-3
    F = m.predict_cif(X.iloc[:3], [0.5, 1, 2])
    assert F.shape == (3, 3) and np.all(np.diff(F, axis=1) >= 0)


def test_rmst_variance_by_bootstrap():
    rng = np.random.default_rng(0)
    t = rng.exponential(10, 400)
    c = rng.uniform(0, 25, 400)
    tt, e = np.minimum(t, c), (t <= c).astype(int)
    val, se = sm.rmst(tt, e, 15)
    boots = [sm.rmst(tt[i], e[i], 15)[0] for i in (rng.integers(0, 400, 400) for _ in range(300))]
    assert abs(np.std(boots) / se - 1) < 0.2
    assert abs(val - 10 * (1 - np.exp(-1.5))) < 3 * se


def test_rmst_test_and_rmtl():
    X, t, e = make_competing_risks(500, random_state=2)
    g = np.where(X["x0"] > 0, "hi", "lo")
    r = sm.rmst_test(t, e > 0, g, 2.0)
    assert r.table.shape == (2, 2) and 0 <= r.p_value <= 1
    tau = 2.0
    total = sm.rmtl(t, e, tau, 1) + sm.rmtl(t, e, tau, 2)
    assert abs(tau - sm.rmst(t, e > 0, tau)[0] - total) < 1e-8


def test_pseudo_observations():
    lifelines = pytest.importorskip("lifelines")
    r = lifelines.datasets.load_rossi()
    po = sm.pseudo_observations(r.week, r.arrest, "survival", times=[20, 40])
    km = sm.KaplanMeier().fit(r.week, r.arrest)
    assert np.allclose(po.mean(0), km.predict([20, 40]))
    n = len(r)
    m = np.ones(n, bool)
    m[7] = False
    direct = n * km.predict([20])[0] - (n - 1) * sm.KaplanMeier().fit(r.week[m], r.arrest[m]).predict([20])[0]
    assert abs(po[7, 0] - direct) < 1e-10
    prm = sm.pseudo_observations(r.week, r.arrest, "rmst", tau=40)
    assert abs(prm.mean() - km.rmst(40)) < 1e-8
    reg = sm.PseudoRegression("rmst", tau=50).fit(r[["fin", "age", "prio"]], r.week, r.arrest)
    assert reg.summary_.loc["prio", "coef"] < 0


def test_pseudo_cif_regression_direction():
    X, t, e = make_competing_risks(500, random_state=4)
    reg = sm.PseudoRegression("cif", times=[0.5, 1.0], cause=1, link="cloglog").fit(X, t, e)
    assert reg.summary_.loc["x0", "coef"] > 0 > reg.summary_.loc["x1", "coef"]


def test_mixture_cure_recovers():
    t, e, z, x, _ = make_cure(2000, random_state=3)
    m = sm.MixtureCure().fit(t, e, Z=z[:, None], X=x[:, None])
    est = m.summary_["estimate"].to_numpy()
    assert np.allclose(est, [0.5, 1.0, np.log(2), np.log(1.5), 0.7], atol=0.15)
    S = m.survival_function([0, 5, 100], Z=np.zeros((1, 1)), X=np.zeros((1, 1)))
    assert S[0, 0] == pytest.approx(1.0) and S[0, -1] == pytest.approx(m.cure_probability(np.zeros((1, 1)))[0],
                                                                       abs=1e-6)


def test_stacking_close_to_cox():
    lifelines = pytest.importorskip("lifelines")
    r = lifelines.datasets.load_rossi()
    X = r[["fin", "age", "prio"]]
    st = sm.SurvivalStacking(n_bins=None).fit(X, r.week, r.arrest)
    risk = st.predict_risk(X)
    cox = lifelines.CoxPHFitter().fit(r[["fin", "age", "prio", "week", "arrest"]], "week", "arrest")
    c1 = sm.concordance_index(r.week, r.arrest, risk)
    c2 = sm.concordance_index(r.week, r.arrest, cox.predict_partial_hazard(X).to_numpy())
    assert abs(c1 - c2) < 0.01


def test_metrics_against_sksurv():
    sk = pytest.importorskip("sksurv.metrics")
    from sksurv.util import Surv

    X, t, e, C, T = make_type1_censored(600, random_state=0)
    risk = -X["a"].to_numpy() + np.random.default_rng(0).normal(0, 0.3, 600)
    assert abs(sm.concordance_index(t, e, risk) - sk.concordance_index_censored(e.astype(bool), t, risk)[0]) < 1e-6
    y = Surv.from_arrays(e.astype(bool), t)
    assert abs(sm.uno_concordance(t, e, risk, 4) - sk.concordance_index_ipcw(y, y, risk, 4)[0]) < 1e-4
    S = np.exp(-np.outer(np.exp(-risk), [1, 2, 3]) / 3)
    assert np.allclose(sm.brier_score(t, e, S, [1, 2, 3]), sk.brier_score(y, y, S, [1, 2, 3])[1], atol=1e-4)


def test_d_calibration_uniform():
    rng = np.random.default_rng(0)
    T = rng.exponential(2, 3000)
    C = rng.exponential(4, 3000)
    t, e = np.minimum(T, C), (T <= C).astype(int)
    assert sm.d_calibration(t, e, np.exp(-t / 2))["p_value"] > 0.01
    assert sm.d_calibration(t, e, np.exp(-t / 0.5))["p_value"] < 1e-6


@pytest.mark.parametrize("method", ["adaptive", "fixed"])
def test_conformal_coverage(method):
    X, t, e, C, _ = make_type1_censored(3000, random_state=1)
    Xt, _, _, _, Tt = make_type1_censored(2000, random_state=2)
    cs = sm.ConformalSurvival(alpha=0.1, method=method, random_state=0).fit(X, t, e, C)
    L = cs.predict(Xt)
    assert 0.86 <= cs.coverage(L, Tt) <= 0.97
    assert np.all(L >= 0)


def test_duration_root_cause():
    rng = np.random.default_rng(0)
    n = 500
    df = pd.DataFrame({"product": rng.choice(list("ABC"), n), "operator": rng.choice(["o1", "o2"], n)})
    rate = np.exp(np.where(df["product"] == "C", -0.9, 0.0))
    df["t"] = rng.exponential(1 / rate) * 30 + 1
    m = sm.DurationRootCause(["product", "operator"]).fit(df, "t")
    assert m.factor_tests_.loc["product", "p"] < 1e-4 and m.factor_tests_.loc["operator", "p"] > 0.001
    lv = m.level_durations("product")
    assert lv.index[0] == "C" and lv["excess"].min() == 0
