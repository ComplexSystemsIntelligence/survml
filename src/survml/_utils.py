"""Small helpers shared by the modules (input checks, step functions, random generators)."""

from __future__ import annotations

import numpy as np
import pandas as pd


def as_rng(random_state=None) -> np.random.Generator:
    """A NumPy generator from a seed, a generator or ``None``."""
    if isinstance(random_state, np.random.Generator):
        return random_state
    return np.random.default_rng(random_state)


def check_surv(time, event=None, weights=None):
    """Validate a right-censored sample.

    Returns ``time`` (float, non-negative), ``event`` (int; 0 = censored,
    1, 2, ... = cause of the event) and ``weights`` (float, non-negative).
    ``event=None`` means that every time is an event time.
    """
    t = np.asarray(time, dtype=float).ravel()
    if t.size == 0:
        raise ValueError("empty sample")
    if np.any(~np.isfinite(t)) or np.any(t < 0):
        raise ValueError("times must be finite and non-negative")
    if event is None:
        e = np.ones(t.size, dtype=int)
    else:
        e_raw = np.asarray(event).ravel()
        if e_raw.dtype == bool:
            e = e_raw.astype(int)
        else:
            e = np.asarray(e_raw, dtype=float)
            if np.any(e != np.round(e)) or np.any(e < 0):
                raise ValueError("event codes must be 0 (censored) or positive integers (causes)")
            e = e.astype(int)
        if e.size != t.size:
            raise ValueError("time and event have different lengths")
    if weights is None:
        w = np.ones(t.size)
    else:
        w = np.asarray(weights, dtype=float).ravel()
        if w.size != t.size or np.any(w < 0) or np.any(~np.isfinite(w)):
            raise ValueError("weights must be finite, non-negative and as long as time")
    return t, e, w


def step_eval(x, y, t, left: float = 1.0) -> np.ndarray:
    """Evaluate a right-continuous step function given by jump points ``x`` and values ``y``.

    ``y[k]`` holds on ``[x[k], x[k+1])``; before ``x[0]`` the value is ``left``.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    t = np.asarray(t, dtype=float)
    if y.size == 0:
        return np.full(t.shape, float(left))
    idx = np.searchsorted(x, t, side="right") - 1
    return np.where(idx >= 0, y[np.clip(idx, 0, None)], left)


def as_frame(X, prefix: str = "x") -> pd.DataFrame | None:
    """``None``, an array or a DataFrame → DataFrame (columns named ``prefix0, prefix1, ...``)."""
    if X is None:
        return None
    if isinstance(X, pd.DataFrame):
        return X
    if isinstance(X, pd.Series):
        return X.to_frame()
    a = np.asarray(X)
    if a.ndim == 1:
        a = a[:, None]
    return pd.DataFrame(a, columns=[f"{prefix}{k}" for k in range(a.shape[1])])


def holm(pvalues) -> np.ndarray:
    """Holm's step-down adjustment of p-values (family-wise error rate)."""
    p = np.asarray(pvalues, dtype=float)
    m = p.size
    order = np.argsort(p)
    adj = np.empty(m)
    run = 0.0
    for rank, k in enumerate(order):
        run = max(run, min(1.0, (m - rank) * p[k]))
        adj[k] = run
    return adj


def logsumexp(a, axis=None):
    a = np.asarray(a, dtype=float)
    m = np.max(a, axis=axis, keepdims=True)
    m = np.where(np.isfinite(m), m, 0.0)
    out = np.log(np.sum(np.exp(a - m), axis=axis, keepdims=True)) + m
    return np.squeeze(out, axis=axis) if axis is not None else out.item()
