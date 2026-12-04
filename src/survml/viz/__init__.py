"""Static visualizations of the integrated survival analyses (matplotlib).

Every function returns the ``Axes`` (or ``Figure``) and accepts ``ax=``. The
house style of the ComplexSystemsIntelligence toolboxes is used: Pannon blue
``#285780`` for the main curve, the colour-blind-safe Okabe–Ito colours for
clusters, causes and rules, gray for context, vermilion for warnings.
"""

from __future__ import annotations

from typing import Mapping, Sequence

import numpy as np
import pandas as pd
from matplotlib import pyplot as plt

from ._style import BRAND, GRAY, INK, LIGHT, VERM, ax_or_new, cat_colors, despine

__all__ = ["plot_km", "plot_survival_curves", "plot_cif", "plot_mixture", "plot_memberships",
           "plot_confidence_function", "plot_rules", "plot_forest", "plot_lpb", "plot_miscoverage",
           "plot_cure", "plot_level_durations", "plot_pattern_cif", "plot_brier"]


def _steps(x, y, ax, start=1.0, **kw):
    x = np.concatenate([[0.0], np.asarray(x, dtype=float)])
    y = np.concatenate([[start], np.asarray(y, dtype=float)])
    return ax.step(x, y, where="post", **kw)


def plot_km(km, ax=None, label: str | None = None, color: str = BRAND, ci: bool = True, censor_marks: bool = False):
    """Kaplan–Meier curve with its pointwise confidence band."""
    ax = ax_or_new(ax)
    _steps(km.timeline_, km.survival_, ax, color=color, lw=1.6, label=label)
    if ci:
        x = np.concatenate([[0.0], km.timeline_])
        ax.fill_between(x, np.r_[1.0, km.ci_lower_], np.r_[1.0, km.ci_upper_], step="post", color=color,
                        alpha=0.15, lw=0)
    if censor_marks and hasattr(km, "table_"):
        tab = km.table_
        cx = tab["time"][tab["censored"] > 0].to_numpy()
        ax.plot(cx, km.predict(cx), "|", color=color, ms=5, mew=0.8)
    ax.set_ylim(-0.02, 1.02)
    ax.set_xlabel("time")
    ax.set_ylabel("survival probability")
    despine(ax)
    if label:
        ax.legend(frameon=False, fontsize=8)
    return ax


def plot_survival_curves(times, curves: Mapping[str, np.ndarray], ax=None, colors=None, ylabel="survival probability",
                         styles=None):
    """Several smooth curves on a common time grid (e.g. model predictions)."""
    ax = ax_or_new(ax)
    cols = colors or cat_colors(len(curves))
    for k, (lab, y) in enumerate(curves.items()):
        ls = (styles or {}).get(lab, "-")
        ax.plot(times, y, color=cols[k], lw=1.6, ls=ls, label=lab)
    ax.set_xlabel("time")
    ax.set_ylabel(ylabel)
    ax.set_ylim(-0.02, 1.02)
    despine(ax)
    ax.legend(frameon=False, fontsize=8)
    return ax


def plot_cif(aj, ax=None, names: Mapping[int, str] | None = None, stacked: bool = False, colors=None):
    """Cumulative incidence functions of an :class:`~survml.core.AalenJohansen` fit."""
    ax = ax_or_new(ax)
    cols = colors or cat_colors(len(aj.causes_))
    base = np.zeros_like(aj.timeline_)
    for k, c in enumerate(aj.causes_):
        y = aj.cif_[int(c)]
        lab = (names or {}).get(int(c), f"cause {c}")
        if stacked:
            x = np.concatenate([[0.0], aj.timeline_])
            ax.fill_between(x, np.r_[0, base], np.r_[0, base + y], step="post", color=cols[k], alpha=0.75, lw=0,
                            label=lab)
            base = base + y
        else:
            _steps(aj.timeline_, y, ax, start=0.0, color=cols[k], lw=1.6, label=lab)
    ax.set_xlabel("time")
    ax.set_ylabel("cumulative incidence")
    ax.set_ylim(-0.02, 1.02)
    despine(ax)
    ax.legend(frameon=False, fontsize=8)
    return ax


def plot_mixture(model, ax=None, times=None, show_km: bool = True, show_population: bool = True, labels=None):
    """Local survival models of a :class:`~survml.mixture.ClusterWeightedSurvival` with the
    membership-weighted Kaplan–Meier curves of the training data (validation)."""
    ax = ax_or_new(ax)
    t_train = model._train[0]
    times = np.linspace(0, np.quantile(t_train, 0.99), 300) if times is None else times
    S = model.component_survival(times)
    cols = cat_colors(model.n_components)
    kms = model.cluster_kaplan_meier() if show_km else []
    for j in range(model.n_components):
        lab = (labels or {}).get(j, f"cluster {j + 1} ({model.weights_[j]:.0%})")
        ax.plot(times, S[j], color=cols[j], lw=1.8, label=lab)
        if show_km:
            _steps(kms[j].timeline_, kms[j].survival_, ax, color=cols[j], lw=0.8, ls="--", alpha=0.9)
    if show_population:
        ax.plot(times, model.population_survival(times), color=INK, lw=1.0, ls=":", label="population")
    ax.set_xlabel("time")
    ax.set_ylabel("survival probability")
    ax.set_ylim(-0.02, 1.02)
    ax.text(0.99, 0.98, "solid: local model   dashed: weighted Kaplan–Meier", transform=ax.transAxes, ha="right",
            va="top", fontsize=7, color=GRAY)
    despine(ax)
    ax.legend(frameon=False, fontsize=8, loc="lower left")
    return ax


def plot_memberships(model, variables: Sequence[str] | None = None, X=None, ncols: int = 3, fig=None):
    """Gaussian membership functions of the continuous variables (fuzzy rule antecedents)."""
    variables = list(variables or model.continuous_)
    nr = int(np.ceil(len(variables) / ncols))
    nc = min(ncols, len(variables))
    if fig is None:
        fig, axes = plt.subplots(nr, nc, figsize=(3.0 * nc, 2.1 * nr), squeeze=False)
    else:
        axes = np.atleast_2d(fig.subplots(nr, nc, squeeze=False))
    cols = cat_colors(model.n_components)
    for k, v in enumerate(variables):
        ax = axes[k // nc, k % nc]
        i = model.continuous_.index(v)
        lo = (model.means_[:, i] - 3 * np.sqrt(model.covariances_[:, i, i])).min()
        hi = (model.means_[:, i] + 3 * np.sqrt(model.covariances_[:, i, i])).max()
        if X is not None:
            lo, hi = np.nanmin(X[v]), np.nanmax(X[v])
        x = np.linspace(lo, hi, 300)
        for j in range(model.n_components):
            ax.plot(x, model.membership_function(v, x, j), color=cols[j], lw=1.5)
        ax.set_title(v, fontsize=9, color=INK)
        ax.set_ylim(0, 1.05)
        despine(ax)
    for k in range(len(variables), nr * nc):
        axes[k // nc, k % nc].axis("off")
    fig.tight_layout()
    return fig


def plot_confidence_function(curves, ax=None, colors=None):
    """Time-dependent confidences (DataFrames of ``confidence_function``) with bootstrap bands."""
    ax = ax_or_new(ax)
    if isinstance(curves, pd.DataFrame):
        curves = {"rule": curves}
    cols = colors or cat_colors(len(curves))
    for k, (lab, df) in enumerate(curves.items()):
        ax.step(df["time"], df["confidence"], where="post", color=cols[k], lw=1.6, label=lab)
        if "lower" in df:
            ax.fill_between(df["time"], df["lower"], df["upper"], step="post", color=cols[k], alpha=0.15, lw=0)
    ax.set_xlabel("elapsed time")
    ax.set_ylabel("confidence")
    ax.set_ylim(bottom=0)
    despine(ax)
    ax.legend(frameon=False, fontsize=8)
    return ax


def plot_rules(rules: pd.DataFrame, label_cols=("antecedent", "consequent"), value: str = "confidence",
               ax=None, top: int = 12, color: str = BRAND):
    """Horizontal bars of the strongest rules."""
    r = rules.sort_values(value, ascending=False).head(top).iloc[::-1]

    def lab(row):
        a = row[label_cols[0]]
        a = ", ".join(sorted(map(str, a))) if isinstance(a, (set, frozenset, tuple, list)) else str(a)
        c = row[label_cols[1]]
        c = ", ".join(sorted(map(str, c))) if isinstance(c, (set, frozenset, tuple, list)) else str(c)
        return f"{a or '∅'} ⇒ {c}"

    ax = ax_or_new(ax, figsize=(7.0, 0.28 * len(r) + 0.8))
    ax.barh([lab(row) for _, row in r.iterrows()], r[value], color=color)
    ax.set_xlabel(value)
    ax.tick_params(axis="y", labelsize=7)
    despine(ax)
    return ax


def plot_forest(summary: pd.DataFrame, estimate: str, lower: str, upper: str, ax=None, ref: float = 1.0,
                log: bool = True, color: str = BRAND, xlabel: str | None = None):
    """Forest plot of ratios (hazard, subdistribution hazard, odds) with confidence intervals."""
    s = summary.iloc[::-1]
    ax = ax_or_new(ax, figsize=(6.0, 0.32 * len(s) + 0.8))
    y = np.arange(len(s))
    ax.errorbar(s[estimate], y, xerr=[s[estimate] - s[lower], s[upper] - s[estimate]], fmt="o", color=color,
                ms=4, lw=1.2, capsize=0)
    ax.axvline(ref, color=GRAY, lw=0.8, ls="--")
    ax.set_yticks(y)
    ax.set_yticklabels([str(i) for i in s.index], fontsize=8)
    if log:
        from matplotlib.ticker import FuncFormatter, NullFormatter

        ax.set_xscale("log")
        lo, hi = float(np.nanmin(s[lower])), float(np.nanmax(s[upper]))
        cand = np.array([0.1, 0.2, 0.3, 0.5, 0.7, 1, 1.5, 2, 3, 5, 7, 10, 20, 30, 50, 100])
        ticks = cand[(cand >= min(lo, ref) / 1.05) & (cand <= max(hi, ref) * 1.05)]
        if len(ticks) >= 2:
            ax.set_xticks(ticks)
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
        ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel(xlabel or estimate)
    despine(ax)
    return ax


def plot_lpb(lpb, time, event=None, ax=None, true_time=None):
    """Lower prediction bounds against the observed (or true) times.

    Points below the diagonal miss. With censored observations (``event`` = 0)
    a time below the bound is *unknown* (gray): the subject was still event-free
    when its observation ended.
    """
    ax = ax_or_new(ax, figsize=(4.2, 4.0))
    y = np.asarray(true_time if true_time is not None else time, dtype=float)
    L = np.asarray(lpb, dtype=float)
    below = y < L
    if true_time is None and event is not None:
        ev = np.asarray(event) > 0
        miss, unknown = below & ev, below & ~ev
    else:
        miss, unknown = below, np.zeros_like(below)
    ok = ~below
    ax.scatter(L[ok], y[ok], s=6, color=BRAND, alpha=0.5, lw=0, label=f"covered ({ok.mean():.1%})")
    if unknown.any():
        ax.scatter(L[unknown], y[unknown], s=6, color=GRAY, alpha=0.5, lw=0,
                   label=f"censored before the bound ({unknown.mean():.1%})")
    ax.scatter(L[miss], y[miss], s=8, color=VERM, alpha=0.8, lw=0, label=f"missed ({miss.mean():.1%})")
    m = np.nanmax(np.r_[L[np.isfinite(L)], y])
    ax.plot([0, m], [0, m], color=GRAY, lw=0.8)
    ax.set_xlabel("lower prediction bound")
    ax.set_ylabel("survival time")
    despine(ax)
    ax.legend(frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=1)
    return ax


def plot_miscoverage(conformal, ax=None):
    """Weighted miscoverage estimate α̂(a) of the adaptive conformal method and the chosen â."""
    ax = ax_or_new(ax, figsize=(4.6, 3.0))
    ax.plot(conformal.a_grid_, conformal.alpha_hat_, color=BRAND, lw=1.5, label=r"$\hat\alpha(a)$")
    ax.axhline(conformal.alpha, color=VERM, lw=0.9, ls="--", label=r"target $\alpha$")
    ax.axvline(conformal.a_hat_, color=GRAY, lw=0.9, ls=":", label=rf"$\hat a$ = {conformal.a_hat_:.3f}")
    ax.set_xlabel("quantile level a of the survival model")
    ax.set_ylabel("estimated miscoverage")
    despine(ax)
    ax.legend(frameon=False, fontsize=8)
    return ax


def plot_cure(model, time, event, ax=None, times=None):
    """Kaplan–Meier curve with the fitted population survival and the cure plateau."""
    from ..core import KaplanMeier

    ax = ax_or_new(ax)
    km = KaplanMeier().fit(time, event)
    plot_km(km, ax=ax, label="Kaplan–Meier", color=GRAY)
    times = np.linspace(0, np.max(time), 300) if times is None else times
    pop = model.survival_function(times, Z=model._raw_Z, X=model._raw_X).mean(0)
    ax.plot(times, pop, color=BRAND, lw=1.8, label="mixture cure model")
    ax.axhline(model.cure_fraction_, color=VERM, lw=0.9, ls="--", label=f"cure fraction {model.cure_fraction_:.0%}")
    ax.legend(frameon=False, fontsize=8)
    return ax


def plot_level_durations(table: pd.DataFrame, ax=None, color: str = BRAND):
    """Median durations of the levels of a factor (from :meth:`DurationRootCause.level_durations`)."""
    t = table.sort_values("duration")
    ax = ax_or_new(ax, figsize=(5.0, 0.3 * len(t) + 0.8))
    ax.barh([str(i) for i in t.index], t["duration"], color=color)
    for y, (d, ex) in enumerate(zip(t["duration"], t["excess"])):
        if ex > 0:
            ax.text(d, y, f"  +{ex:.3g}", va="center", fontsize=7, color=VERM)
    ax.set_xlabel("median duration")
    despine(ax)
    return ax


def plot_pattern_cif(curves: Mapping[str, pd.Series], ax=None, colors=None):
    """Step plot of period-wise cumulative incidence curves (baseline and pattern segments)."""
    ax = ax_or_new(ax)
    cols = colors or cat_colors(len(curves))
    for k, (lab, s) in enumerate(curves.items()):
        x = np.concatenate([[s.index.min() - 1], s.index.to_numpy()])
        ax.step(x, np.r_[0, s.fillna(0).to_numpy()], where="post", color=cols[k], lw=1.6, label=lab)
    ax.set_xlabel("period")
    ax.set_ylabel("cumulative incidence")
    ax.set_ylim(-0.02, 1.02)
    despine(ax)
    ax.legend(frameon=False, fontsize=8)
    return ax


def plot_brier(times, scores: Mapping[str, np.ndarray], ax=None):
    """Brier score curves of several models."""
    ax = ax_or_new(ax)
    cols = cat_colors(len(scores))
    for k, (lab, b) in enumerate(scores.items()):
        ax.plot(times, b, color=cols[k], lw=1.5, label=lab)
    ax.set_xlabel("time")
    ax.set_ylabel("Brier score")
    despine(ax)
    ax.legend(frameon=False, fontsize=8)
    return ax


del LIGHT
