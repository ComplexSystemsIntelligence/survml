"""Run every example script and save its figures as PDF for the book.

Usage:  python book/build_figures.py [examples/<section>/plot_xx.py ...]

Figures are written to book/figures/<section>/<script>_<n>.pdf where n is
the 1-based figure number in the script, so that the LaTeX macro
``\\exfig{<section>/<script>_<n>}{caption}{label}`` can include them.
"""

from __future__ import annotations

import pathlib
import runpy
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples"
OUT = ROOT / "book" / "figures"


#: text in the printed book should appear at about this size (points) after the
#: figure is scaled to the text width; wide figures get their fonts enlarged
TARGET_PT = 7.2
TEXT_WIDTH_IN = 5.0


def _book_fonts(fig) -> None:
    """Enlarge the fonts of a wide figure so that they stay legible at text width."""
    import warnings

    from matplotlib.text import Text

    w = fig.get_size_inches()[0]
    k = min(1.6, (TARGET_PT / 8.5) * w / TEXT_WIDTH_IN) if w > TEXT_WIDTH_IN * 1.15 else 1.0
    if k > 1.02:
        for t in fig.findobj(Text):
            t.set_fontsize(t.get_fontsize() * k)
    else:
        k = 1.0

    def layout():
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            try:
                from matplotlib.layout_engine import PlaceHolderLayoutEngine

                eng = fig.get_layout_engine()
                if eng is None or isinstance(eng, PlaceHolderLayoutEngine):
                    # a placeholder (left by tight_layout() or twinx) would do nothing
                    fig.tight_layout(w_pad=1.5)
                else:
                    eng.execute(fig)
            except Exception:  # pragma: no cover - layouts that cannot be tightened
                pass

    if k > 1.0:
        layout()
    # plots whose label layout depends on the font size and the final geometry
    # (survml.viz.plot_srd) recompute it; two passes let the geometry settle
    hooks = [ax._survml_relabel for ax in fig.axes if hasattr(ax, "_survml_relabel")]
    for _ in range(2 if hooks else 0):
        for h in hooks:
            h(k)
        layout()


def build(script: pathlib.Path) -> list[pathlib.Path]:
    section = script.parent.name
    out_dir = OUT / section
    out_dir.mkdir(parents=True, exist_ok=True)
    plt.close("all")
    runpy.run_path(str(script), run_name="__main__")
    written = []
    for n, num in enumerate(plt.get_fignums(), start=1):
        target = out_dir / f"{script.stem}_{n}.pdf"
        fig = plt.figure(num)
        _book_fonts(fig)
        fig.savefig(target, bbox_inches="tight")
        written.append(target)
    plt.close("all")
    return written


def main(argv: list[str]) -> int:
    scripts = [pathlib.Path(a).resolve() for a in argv] if argv else sorted(EXAMPLES.glob("*/plot_*.py"))
    for script in scripts:
        try:
            files = build(script)
            print(f"{script.relative_to(ROOT)}: {len(files)} figure(s)")
        except Exception as exc:  # keep going, report at the end
            print(f"FAILED {script}: {exc!r}", file=sys.stderr)
            return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
