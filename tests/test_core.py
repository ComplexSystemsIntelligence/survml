import numpy as np
import pytest

from survml import AalenJohansen, KaplanMeier, NelsonAalen, logrank_test, pairwise_logrank
from survml.core import bootstrap_band, survival_table

lifelines = pytest.importorskip("lifelines")


@pytest.fixture
def sample():
    rng = np.random.default_rng(1)
    n = 300
    t = rng.exponential(5, n).round(1) + 0.1
    c = rng.integers(0, 3, n)
    g = rng.integers(0, 3, n)
    return t, c, g


def test_km_matches_lifelines(sample):
    t, c, _ = sample
    km = KaplanMeier().fit(t, c > 0)
    ref = lifelines.KaplanMeierFitter().fit(t, c > 0)
    grid = [0.5, 2, 5, 10, 20]
    assert np.allclose(km.predict(grid), ref.predict(grid).to_numpy())
    ci = ref.confidence_interval_.to_numpy()
    assert np.allclose(km.ci_lower_, ci[1:, 0], atol=1e-8)
    assert abs(km.median_ - ref.median_survival_time_) < 1e-12


def test_km_delayed_entry(sample):
    t, c, _ = sample
    entry = np.minimum(np.random.default_rng(2).uniform(0, 2, t.size), t)
    km = KaplanMeier().fit(t, c > 0, entry=entry)
    ref = lifelines.KaplanMeierFitter().fit(t, c > 0, entry=entry)
    assert np.allclose(km.predict([3, 6]), ref.predict([3, 6]).to_numpy())


def test_km_weights_equal_replication():
    t = np.array([1.0, 2, 3, 4, 5])
    e = np.array([1, 0, 1, 1, 0])
    w = np.array([2, 1, 3, 1, 1])
    a = KaplanMeier().fit(t, e, weights=w)
    b = KaplanMeier().fit(np.repeat(t, w), np.repeat(e, w))
    assert np.allclose(a.survival_, b.survival_)


def test_nelson_aalen(sample):
    t, c, _ = sample
    na = NelsonAalen().fit(t, c > 0)
    ref = lifelines.NelsonAalenFitter(nelson_aalen_smoothing=False).fit(t, c > 0)
    assert np.allclose(na.predict([2, 8]), ref.predict([2, 8]).to_numpy())


def test_aalen_johansen_against_sksurv(sample):
    sk = pytest.importorskip("sksurv.nonparametric")
    t, c, _ = sample
    x, y = sk.cumulative_incidence_competing_risks(c, t)
    aj = AalenJohansen().fit(t, c)
    assert np.allclose(aj.predict(x, 1), y[1])
    assert np.allclose(aj.predict(x, 2), y[2])
    assert np.allclose(aj.cif_[1] + aj.cif_[2], 1 - aj.survival_)


def test_logrank(sample):
    from lifelines.statistics import multivariate_logrank_test

    t, c, g = sample
    a = logrank_test(t, c > 0, g)
    b = multivariate_logrank_test(t, g, c > 0)
    assert abs(a.statistic - b.test_statistic) < 1e-8
    a = logrank_test(t, c > 0, g, weighting="fh", p=1, q=1)
    b = multivariate_logrank_test(t, g, c > 0, weightings="fleming-harrington", p=1, q=1)
    assert abs(a.statistic - b.test_statistic) < 1e-6
    pw = pairwise_logrank(t, c > 0, g)
    assert len(pw) == 3 and (pw["p_adjusted"] >= pw["p_value"]).all()


def test_survival_table_and_band(sample):
    t, c, _ = sample
    tab = survival_table(t, c)
    assert tab["at_risk"].iloc[0] == t.size
    assert tab["events"].sum() == (c > 0).sum()
    lo, hi, draws = bootstrap_band(lambda idx: KaplanMeier().fit(t[idx], c[idx] > 0).predict([2, 5]), t.size,
                                   n_boot=50, random_state=0)
    assert draws.shape == (50, 2) and np.all(lo <= hi)
