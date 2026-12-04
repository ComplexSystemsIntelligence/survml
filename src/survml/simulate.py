r"""Synthetic data with known ground truth for tests, examples and the book.

* :func:`make_weibull_mixture` — clusters with Weibull survival, Gaussian and
  categorical covariates, independent censoring (chapter 3);
* :func:`make_period_events` — students with failed courses per semester and
  competing outcomes whose hazards depend on the failures (chapter 4);
* :func:`make_event_log` — traces whose continuations have known
  probabilities and exponential delays, with administrative censoring and a
  terminal event (chapter 5);
* :func:`make_competing_risks` — the Fine–Gray simulation design;
* :func:`make_cure` — a logistic–Weibull mixture cure population;
* :func:`make_type1_censored` — log-normal times with fully observed,
  covariate-dependent censoring times (conformal bounds).
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from ._utils import as_rng

__all__ = ["make_weibull_mixture", "make_period_events", "make_event_log", "make_competing_risks", "make_cure",
           "make_type1_censored"]


def make_weibull_mixture(n: int = 1000, scales=(2.0, 6.0, 15.0), shapes=(0.8, 2.0, 4.0), weights=(0.5, 0.3, 0.2),
                         centers=((0.0, 0.0), (2.0, 1.0), (4.0, -1.0)), spread: float = 0.6,
                         discrete_purity: float = 0.8, censor_max: float = 25.0, random_state=None):
    """Mixture of Weibull clusters with Gaussian (``x0, x1``) and categorical (``d0``) gates.

    Returns ``(time, event, Xc, Xd, cluster)``.
    """
    rng = as_rng(random_state)
    M = len(scales)
    z = rng.choice(M, n, p=np.asarray(weights) / np.sum(weights))
    T = np.asarray(scales)[z] * rng.weibull(np.asarray(shapes)[z])
    C = rng.uniform(0, censor_max, n)
    mu = np.asarray(centers, dtype=float)
    Xc = pd.DataFrame(mu[z] + rng.normal(0, spread, (n, mu.shape[1])), columns=[f"x{k}" for k in range(mu.shape[1])])
    lab = np.where(rng.uniform(size=n) < discrete_purity, z, rng.integers(0, M, n))
    Xd = pd.DataFrame({"d0": np.array([chr(97 + k) for k in range(M)])[lab]})
    return np.minimum(T, C), (T <= C).astype(int), Xc, Xd, z


def make_period_events(n: int = 1000, n_periods: int = 8, items: str = "abcde", random_state=None):
    """Subjects with failed items per period and outcomes 1 = dropout, 2 = graduation, 0 = censored.

    Dropout hazard grows with the number of failures of high-risk subjects;
    items ``a`` and ``b`` are failed more often. Returns ``(events, outcomes)``.
    """
    rng = as_rng(random_state)
    ev, out = [], []
    for s in range(n):
        risk = rng.uniform()
        for k in range(1, n_periods + 1):
            f = [c for c in items if rng.uniform() < (0.1 + 0.3 * risk) * (1.0 if c in "ab" else 0.5)]
            ev += [(s, k, c) for c in f]
            if rng.uniform() < 0.02 + 0.25 * len(f) / len(items) * (risk > 0.5) + 0.15 * ("a" in f and "b" in f):
                out.append((s, k, 1))
                break
            if k == n_periods:
                out.append((s, k, 2 if rng.uniform() < 0.9 else 0))
    return (pd.DataFrame(ev, columns=["subject", "period", "item"]),
            pd.DataFrame(out, columns=["subject", "time", "cause"]))


def make_event_log(n: int = 2000, p_b: float = 0.6, mean_ab: float = 5.0, p_c: float = 0.4, mean_bc: float = 3.0,
                   p_death: float = 0.1, follow_up=(5.0, 40.0), random_state=None):
    """Traces starting with ``A`` (70 %) or ``Q``; ``A`` continues with ``B`` with probability ``p_b``
    after an exponential delay, ``B`` with ``C``; ``death`` is terminal; administrative censoring.

    Returns ``(log, end)``; the true confidence of ``A → B`` within ``t`` is
    ``p_b·(1−exp(−t/mean_ab))`` in the absence of death.
    """
    rng = as_rng(random_state)
    rows, end = [], {}
    for c in range(n):
        stop = rng.uniform(*follow_up)
        first = "A" if rng.uniform() < 0.7 else "Q"
        tr = [(first, 0.0)]
        if first == "A" and rng.uniform() < p_b:
            tb = rng.exponential(mean_ab)
            tr.append(("B", tb))
            if rng.uniform() < p_c:
                tr.append(("C", tb + rng.exponential(mean_bc)))
        elif first == "Q" and rng.uniform() < 0.3:
            tr.append(("B", rng.exponential(2.0)))
        if rng.uniform() < p_death:
            td = rng.exponential(15.0)
            tr = [x for x in tr if x[1] < td] + [("death", td)]
            stop = min(stop, td)
        rows += [(c, e, t) for e, t in tr if t <= stop]
        end[c] = stop
    return pd.DataFrame(rows, columns=["case", "event", "time"]), pd.Series(end)


def make_competing_risks(n: int = 1000, beta=(0.5, -0.5), p: float = 0.4, censor_max: float = 3.0,
                         random_state=None):
    """Fine and Gray (1999) design: :math:`F_1(t|x)=1-[1-p(1-e^{-t})]^{\\exp(x^\\top\\beta)}`.

    Returns ``(X, time, event)`` with ``event`` 0/1/2.
    """
    rng = as_rng(random_state)
    b = np.asarray(beta, dtype=float)
    X = rng.normal(size=(n, b.size))
    eta = X @ b
    P1 = 1 - (1 - p) ** np.exp(eta)
    cause = np.where(rng.uniform(size=n) < P1, 1, 2)
    T = np.empty(n)
    m = cause == 1
    v = rng.uniform(size=m.sum()) * P1[m]
    T[m] = -np.log(1 - (1 - (1 - v) ** (1 / np.exp(eta[m]))) / p)
    T[~m] = rng.exponential(1 / np.exp(0.5 * X[~m, 0]))
    C = rng.uniform(0, censor_max, n)
    return (pd.DataFrame(X, columns=[f"x{k}" for k in range(b.size)]), np.minimum(T, C),
            np.where(T <= C, cause, 0))


def make_cure(n: int = 1000, gamma=(0.5, 1.0), eta: float = 0.7, scale: float = 2.0, shape: float = 1.5,
              censor_max: float = 15.0, random_state=None):
    """Logistic incidence on ``z``, Weibull PH latency on ``x``. Returns ``(time, event, z, x, susceptible)``."""
    rng = as_rng(random_state)
    z = rng.normal(size=n)
    x = rng.normal(size=n)
    pi = 1 / (1 + np.exp(-(gamma[0] + gamma[1] * z)))
    sus = rng.uniform(size=n) < pi
    T = np.where(sus, scale * (rng.exponential(size=n) / np.exp(eta * x)) ** (1 / shape), np.inf)
    C = rng.uniform(0, censor_max, n)
    return np.minimum(T, C), (T <= C).astype(int), z, x, sus


def make_type1_censored(n: int = 2000, random_state=None):
    """Log-normal-type times depending on ``a``; censoring times depending on ``b``, observed for all.

    Returns ``(X, time, event, censor_time, true_time)``.
    """
    rng = as_rng(random_state)
    X = rng.uniform(-1, 1, (n, 2))
    T = np.exp(1 + 0.8 * X[:, 0] + 0.4 * rng.normal(size=n)) * rng.exponential(1, n) ** 0.5
    C = rng.exponential(4 + 2 * X[:, 1], n) + 0.5
    return (pd.DataFrame(X, columns=["a", "b"]), np.minimum(T, C), (T <= C).astype(int), C, T)
