"""EM of the cluster-weighted model when a cluster is left with almost no events."""

import warnings

import numpy as np
import pytest

from survml.distributions import DISTRIBUTIONS, LogLogistic, Weibull
from survml.mixture import ClusterWeightedSurvival


@pytest.mark.parametrize("name", sorted(DISTRIBUTIONS))
def test_loglik_terms_are_never_nan(name):
    t = np.array([1e-9, 1e-3, 1.0, 1e3, 1e6])
    dist = DISTRIBUTIONS[name]()
    with np.errstate(all="ignore"):
        for d in (0.0, 1.0):
            for shape in (0.033, 1.0, 80.0):
                assert not np.isnan(dist.loglik_terms(t, np.full(5, d), 0.033, shape)).any()


def test_weibull_censored_far_tail():
    with np.errstate(all="ignore"):
        assert Weibull().loglik_terms(np.array([1000.0]), np.array([0.0]), 0.033, 80.0)[0] == -np.inf


def test_loglogistic_far_tail_is_finite():
    # log S = -log(1 + z^b) -> -b log z; z^b itself overflows
    z, b = 1e6, 80.0
    assert LogLogistic().logsf(np.array([z]), 1.0, b)[0] == pytest.approx(-b * np.log(z))
    assert np.isfinite(LogLogistic().logpdf(np.array([z]), 1.0, b)[0])


def test_weibull_without_events_keeps_the_previous_parameters():
    t = [1.0, 2, 3, 4, 5]
    prev = Weibull().fit(t, [1, 0, 0, 0, 0], [1e-9, 1, 1, 1, 1])
    assert Weibull().fit(t, [1, 0, 0, 0, 0], [1e-11, 1, 1, 1, 1], init=prev) == pytest.approx(prev)


def _censored(seed):
    r = np.random.default_rng(seed)
    z = r.integers(0, 3, 90)
    t = np.array([1.0, 5.0, 25.0])[z] * r.weibull(2.0, 90)
    c = r.exponential(4.0, 90)
    X = np.array([[0, 0], [4, 0], [0, 4]])[z] + r.normal(size=(90, 2))
    return np.minimum(t, c), (t <= c).astype(float), X


@pytest.mark.parametrize("seed", range(8))
def test_likelihood_does_not_fall(seed):
    t, d, X = _censored(seed)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m = ClusterWeightedSurvival(6, n_init=2, reg_covar=1e-9, random_state=seed).fit(t, d, Xc=X)
    assert np.diff(m.history_).min() > -1e-2


def test_refit_with_more_components_and_no_leak_between_fits():
    r = np.random.default_rng(0)
    t, X = r.weibull(1.5, 200), r.normal(size=(200, 2))
    m = ClusterWeightedSurvival(2, n_init=1, random_state=0).fit(t, None, Xc=X)
    m.n_components = 4
    m.fit(t, None, Xc=X)
    fresh = ClusterWeightedSurvival(4, n_init=1, random_state=0).fit(t, None, Xc=X)
    assert m.loglik_ == pytest.approx(fresh.loglik_, abs=1e-12)
    np.testing.assert_allclose(m.scales_, fresh.scales_, rtol=0, atol=0)


def test_warning_when_a_cluster_has_almost_no_events():
    r = np.random.default_rng(1)
    X = np.r_[r.normal(0, 0.3, (60, 2)), r.normal(8, 0.3, (20, 2))]
    t = r.weibull(1.5, 80)
    d = np.r_[np.ones(60), np.zeros(20)]
    with pytest.warns(UserWarning, match="effective events"):
        ClusterWeightedSurvival(2, random_state=0).fit(t, d, Xc=X)
