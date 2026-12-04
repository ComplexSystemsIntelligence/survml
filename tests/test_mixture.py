import numpy as np
import pytest

from survml import ClusterWeightedSurvival, select_n_components
from survml.distributions import DISTRIBUTIONS, Lifetime, Weibull, get_distribution
from survml.simulate import make_weibull_mixture


def test_weibull_closed_form_equals_optimizer():
    rng = np.random.default_rng(0)
    t = rng.weibull(1.7, 300) * 3
    w = rng.uniform(size=300)
    d = (rng.uniform(size=300) < 0.7).astype(float)
    for dd in (None, d):
        a = Weibull().fit(t, dd, w)
        b = Lifetime.fit(Weibull(), t, dd, w)
        assert np.allclose(a, b, rtol=1e-4)


@pytest.mark.parametrize("name", sorted(DISTRIBUTIONS))
def test_distributions_recover_parameters(name):
    dist = get_distribution(name)
    rng = np.random.default_rng(3)
    scale, shape = 4.0, (1.0 if name == "exponential" else 1.8)
    t = dist.ppf(rng.uniform(size=4000), scale, shape)
    s, b = dist.fit(t)
    assert abs(s / scale - 1) < 0.08 and abs(b / shape - 1) < 0.08
    assert abs(dist.median(scale, shape) - np.median(t)) / np.median(t) < 0.1


def test_mixture_recovers_clusters():
    t, e, Xc, Xd, z = make_weibull_mixture(1500, random_state=0)
    m = ClusterWeightedSurvival(3, random_state=1).fit(t, e, Xc, Xd)
    assert m.converged_
    order = np.argsort(m.scales_)
    assert np.allclose(m.scales_[order], [2, 6, 15], rtol=0.15)
    assert np.allclose(m.shapes_[order], [0.8, 2, 4], rtol=0.2)
    # cluster labels agree with the truth up to permutation
    from itertools import permutations

    acc = max(np.mean(np.array(p)[m.labels_] == z) for p in permutations(range(3)))
    assert acc > 0.9
    P = m.predict_proba(Xc, Xd)
    assert np.allclose(P.sum(1), 1)
    S = m.survival_function([1, 5, 10], Xc.iloc[:5], Xd.iloc[:5])
    assert S.shape == (5, 3) and np.all(np.diff(S, axis=1) <= 1e-12)
    assert len(m.to_rules()) == 3 and "IF" in str(m.to_rules()[0])
    kms = m.cluster_kaplan_meier()
    assert len(kms) == 3


def test_history_monotone_and_selection():
    t, e, Xc, Xd, _ = make_weibull_mixture(800, random_state=2)
    m = ClusterWeightedSurvival(3, n_init=1, random_state=0).fit(t, e, Xc, Xd)
    h = np.array(m.history_)
    assert np.all(np.diff(h) > -1e-6 * np.abs(h[1:]))
    tab, best = select_n_components(t, e, Xc, Xd, range(1, 5), criterion="bic", n_init=2, random_state=0)
    assert best.n_components == 3
    assert tab.loc[3, "n_parameters"] == best.n_parameters_


def test_no_covariates_and_diag():
    rng = np.random.default_rng(5)
    t = np.r_[rng.weibull(1.0, 500) * 2, rng.weibull(4.0, 500) * 12]
    m = ClusterWeightedSurvival(2, covariance="diag", random_state=0).fit(t)
    assert np.allclose(sorted(m.scales_), [2, 12], rtol=0.25)
    assert m.predict_proba().shape == (1, 2)
