"""Shared palette and drawing helpers of the static visualizations.

The palette is the house style of the ComplexSystemsIntelligence toolboxes:
Pannon blue for structure, the colour-blind-safe Okabe–Ito colours for
categories, gray for context, vermilion for misses and warnings.
"""

from __future__ import annotations

import matplotlib.colors as mcolors
import numpy as np
from matplotlib import pyplot as plt

OKABE_ITO = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#F0E442"]
EXTRA = ["#1B9E9E", "#8C6BB1", "#B2742F", "#5A8F29", "#C2185B", "#3B6FB6", "#E07B91", "#6E7F80"]
CATEGORICAL = OKABE_ITO + EXTRA

BRAND = "#285780"
NAVY = "#14304A"
INK = "#1F2A36"
GRAY = "#8A96A3"
LIGHT = "#D9DEE4"
PAPER = "#F4F6F8"
VERM = "#D55E00"
GREEN = "#009E73"
AMBER = "#E69F00"
WINE = "#7A0019"


BRAND_SEQ = mcolors.LinearSegmentedColormap.from_list("survml_seq", ["#CFE3F3", "#7FB2DA", BRAND, NAVY])
BRAND_HEAT = mcolors.LinearSegmentedColormap.from_list("survml_heat", ["#FFFFFF", "#CFE3F3", "#7FB2DA", BRAND, NAVY])
DIVERGING = mcolors.LinearSegmentedColormap.from_list("survml_div", ["#D55E00", "#F3E6DC", "#FFFFFF", "#DCE7F2", "#0072B2"])


def ax_or_new(ax=None, figsize=(7.0, 3.2)):
    if ax is None:
        _, ax = plt.subplots(figsize=figsize)
    return ax


def despine(ax, keep=("left", "bottom")):
    for s in ("top", "right", "left", "bottom"):
        ax.spines[s].set_visible(s in keep)
    return ax


def clean(ax, equal: bool = False):
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    if equal:
        ax.set_aspect("equal")
    return ax


def scale(values, lo: float, hi: float, vmin=None, vmax=None) -> np.ndarray:
    """Linear rescaling of ``values`` to ``[lo, hi]`` (constant input → midpoint)."""
    v = np.asarray(values, dtype=float)
    a = np.nanmin(v) if vmin is None else vmin
    b = np.nanmax(v) if vmax is None else vmax
    if not np.isfinite(a) or not np.isfinite(b) or b - a < 1e-12:
        return np.full(v.shape, (lo + hi) / 2)
    return lo + (np.clip(v, a, b) - a) / (b - a) * (hi - lo)


def cat_colors(n: int) -> list[str]:
    """``n`` categorical colours (Okabe–Ito first)."""
    return [CATEGORICAL[k % len(CATEGORICAL)] for k in range(n)]


def legend_patches(mapping: dict, ax, title=None, loc="upper left", bbox=(1.01, 1.0), ncol=1, fontsize=8):
    from matplotlib.patches import Patch

    handles = [Patch(facecolor=c, edgecolor="none", label=str(k)) for k, c in mapping.items()]
    return ax.legend(handles=handles, title=title, loc=loc, bbox_to_anchor=bbox, frameon=False, fontsize=fontsize,
                     title_fontsize=fontsize, ncol=ncol)


def text_color(bg) -> str:
    r, g, b = mcolors.to_rgb(bg)
    return INK if (0.299 * r + 0.587 * g + 0.114 * b) > 0.6 else "white"


def place_labels(ax, anchors, labels, fontsize: float = 7.0, color="black", origin=(0.0, 0.0), merge: float = 0.012,
                 pad_pt: float = 1.5, avoid=(), marker_px: float = 7.0):
    """Put text labels next to anchor points without overlaps; returns a ``relabel(scale)`` function.

    Anchors closer than ``merge`` (as a fraction of the larger data span) share one
    label ("C1, C3"). Each label starts just outside its anchor, away from
    ``origin``; when it would overlap a label already placed, it moves along the
    vertical in growing steps, and a thin leader connects it to its anchor. The
    positions are computed in display coordinates for the current layout;
    ``relabel(scale)`` removes the labels and places them again with the font
    size multiplied by ``scale`` (used when fonts are enlarged afterwards).
    """
    anchors = np.asarray(anchors, dtype=float).reshape(-1, 2)
    labels = [str(t) for t in labels]
    state = {"artists": []}

    def relabel(scale: float = 1.0) -> None:
        for a in state["artists"]:
            a.remove()
        state["artists"] = []
        if not len(labels):
            return
        try:
            ax.apply_aspect()
        except Exception:  # pragma: no cover
            pass
        fs = fontsize * scale
        span = max(np.ptp(np.r_[anchors[:, 0], ax.get_xlim()]), np.ptp(np.r_[anchors[:, 1], ax.get_ylim()]), 1e-12)
        groups = []
        for i, a in enumerate(anchors):
            for g in groups:
                if np.hypot(*(anchors[g[0]] - a)) < merge * span:
                    g.append(i)
                    break
            else:
                groups.append([i])
        dpi = ax.figure.dpi
        to_px = dpi / 72.0
        placed = []
        trans = ax.transData
        # the markers themselves and the given artists (e.g. ring labels) are obstacles
        for a in trans.transform(anchors):
            r = 0.5 * marker_px * to_px
            placed.append((a[0] - r, a[1] - r, a[0] + r, a[1] + r))
        renderer = ax.figure.canvas.get_renderer()
        for art in avoid:
            try:
                e = art.get_window_extent(renderer)
                placed.append((e.x0, e.y0, e.x1, e.y1))
            except Exception:  # pragma: no cover
                pass
        inv = trans.inverted()
        order = sorted(range(len(groups)), key=lambda k: -anchors[groups[k][0], 1])
        for k in order:
            g = groups[k]
            text = ", ".join(labels[i] for i in g)
            a = anchors[g[0]]
            ap = trans.transform(a)
            op = trans.transform(origin)
            d = ap - op
            nd = np.hypot(*d)
            u = d / nd if nd > 0 else np.array([1.0, 0.0])
            w = 0.58 * fs * len(text) * to_px + 2 * pad_pt * to_px
            h = 1.25 * fs * to_px + 2 * pad_pt * to_px
            start = ap + u * (0.6 * h + 2 * to_px)
            ha = "left" if u[0] >= -0.2 else "right"
            if abs(u[0]) < 0.2:
                ha = "center"

            def box(c, ha=ha, w=w, h=h):
                x0 = c[0] if ha == "left" else (c[0] - w if ha == "right" else c[0] - w / 2)
                return (x0, c[1] - h / 2, x0 + w, c[1] + h / 2)

            def free(b):
                return all(b[2] <= q[0] or b[0] >= q[2] or b[3] <= q[1] or b[1] >= q[3] for q in placed)

            c = start.copy()
            # keep the label inside the axes; a label pushed back over its arrow moves above it
            bb = ax.get_window_extent()
            b0 = box(c)
            if b0[0] < bb.x0 + 2:
                c[0] += bb.x0 + 2 - b0[0]
                c[1] += 0.9 * h
            elif b0[2] > bb.x1 - 2:
                c[0] -= b0[2] - (bb.x1 - 2)
                c[1] += 0.9 * h
            b0 = box(c)
            if b0[3] > bb.y1 - 2:
                c[1] -= b0[3] - (bb.y1 - 2)
            elif b0[1] < bb.y0 + 2:
                c[1] += bb.y0 + 2 - b0[1]
            start = c.copy()
            step = 0
            while not free(box(c)) and step < 60:
                step += 1
                off = (step + 1) // 2 * (0.55 * h) * (1 if step % 2 else -1)
                c = start + np.array([0.0, off])
            b = box(c)
            placed.append(b)
            xy = inv.transform(c)
            t = ax.text(xy[0], xy[1], text, fontsize=fs, color=color, ha=ha, va="center", zorder=5)
            state["artists"].append(t)
            if np.hypot(*(c - start)) > 0.6 * h:
                lead = inv.transform(np.array([ap + u * 2 * to_px, c]))
                ln, = ax.plot(lead[:, 0], lead[:, 1], color=color, lw=0.4, alpha=0.7, zorder=4)
                state["artists"].append(ln)

    relabel(1.0)
    return relabel
