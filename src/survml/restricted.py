r"""Restricted mean survival time and restricted mean time lost.

The restricted mean survival time :math:`\mathrm{RMST}(\tau)=\int_0^\tau S(u)\,du`
is the expected event-free time within a horizon :math:`\tau`. It needs no
proportional-hazards assumption and reads in time units, so it is the
recommended alternative to the hazard ratio when hazards cross (Royston and
Parmar, 2013, BMC Med. Res. Methodol. 13: 152; Uno et al., 2014, J. Clin.
Oncol. 32: 2380–2385). The variance of the Kaplan–Meier-based estimate is

.. math:: \widehat{\mathrm{Var}}=\sum_{t_f\le\tau}\Bigl[\int_{t_f}^{\tau}\hat S(u)\,du\Bigr]^2\frac{m_f}{N_f(N_f-m_f)} .

With competing risks the restricted mean time lost to cause :math:`c`,
:math:`\mathrm{RMTL}_c(\tau)=\int_0^\tau F_c(u)\,du`, splits the time lost
:math:`\tau-\mathrm{RMST}(\tau)` by cause (Andersen, 2013, Stat. Med. 32: 5278–5285).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy import stats

from ._utils import check_surv
from .core import AalenJohansen, KaplanMeier

__all__ = ["rmst", "rmst_test", "rmtl", "RMSTComparison"]


def rmst(time, event, tau: float, weights=None) -> tuple:
    """Kaplan–Meier RMST up to ``tau`` and its standard error: ``(rmst, se)``."""
    km = KaplanMeier().fit(time, event, weights)
    tf, S, N, d = km.timeline_, km.survival_, km.at_risk_, km.events_
    keep = tf <= tau
    x = np.concatenate([[0.0], tf[tf < tau], [tau]])
    y = np.concatenate([[1.0], S[tf < tau]])
    seg = np.diff(x) * y
    value = float(seg.sum())
    # area from each event time to tau
    tail = np.concatenate([np.cumsum(seg[::-1])[::-1][1:], [0.0]])  # area after t_f (for t_f < tau)
    tail = tail[: int(np.sum(tf < tau))]
    tff, Nf, df = tf[tf < tau], N[tf < tau], d[tf < tau]
    with np.errstate(divide="ignore", invalid="ignore"):
        g = np.where((Nf - df) > 0, df / (Nf * (Nf - df)), 0.0)
    var = float(np.sum(tail**2 * g))
    del keep, tff
    return value, float(np.sqrt(var))


def rmtl(time, event, tau: float, cause: int = 1) -> float:
    r"""Restricted mean time lost to ``cause``: :math:`\int_0^\tau\widehat{\mathrm{CIF}}_c(u)du`."""
    aj = AalenJohansen().fit(time, event)
    tf = aj.timeline_
    F = aj.cif_.get(int(cause), np.zeros_like(tf))
    x = np.concatenate([tf[tf < tau], [tau]])
    y = F[tf < tau]
    return float(np.sum(np.diff(x) * y)) if y.size else 0.0


@dataclass
class RMSTComparison:
    """Result of :func:`rmst_test`."""

    tau: float
    table: pd.DataFrame
    difference: float
    difference_ci: tuple
    ratio: float
    ratio_ci: tuple
    p_value: float

    def __repr__(self) -> str:  # pragma: no cover - cosmetic
        return (f"RMSTComparison(tau={self.tau:g}, diff={self.difference:.3f} "
                f"[{self.difference_ci[0]:.3f}, {self.difference_ci[1]:.3f}], ratio={self.ratio:.3f}, "
                f"p={self.p_value:.4g})")


def rmst_test(time, event, group, tau: float, conf_level: float = 0.95) -> RMSTComparison:
    """Two-sample comparison of RMST: difference and ratio with Wald confidence intervals.

    The second group (in order of appearance) is compared with the first:
    ``difference = RMST_2 − RMST_1``, ``ratio = RMST_2 / RMST_1`` (delta method on the log scale).
    """
    t, e, _ = check_surv(time, event)
    g = np.asarray(group)
    labs = list(pd.unique(g))
    if len(labs) != 2:
        raise ValueError("rmst_test compares exactly two groups")
    vals = [rmst(t[g == lab], e[g == lab], tau) for lab in labs]
    (m1, s1), (m2, s2) = vals
    z = stats.norm.ppf(0.5 + conf_level / 2)
    diff = m2 - m1
    sd = np.hypot(s1, s2)
    lr = np.log(m2 / m1)
    slr = np.sqrt((s1 / m1) ** 2 + (s2 / m2) ** 2)
    tab = pd.DataFrame({"rmst": [m1, m2], "se": [s1, s2]}, index=labs)
    return RMSTComparison(tau, tab, diff, (diff - z * sd, diff + z * sd), float(np.exp(lr)),
                          (float(np.exp(lr - z * slr)), float(np.exp(lr + z * slr))),
                          float(2 * stats.norm.sf(abs(diff / sd))))
