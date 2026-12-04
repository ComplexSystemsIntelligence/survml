"""Generate docs/api/*.rst (autosummary stubs) from the public API of every module."""

from __future__ import annotations

import importlib
import inspect
import pathlib

ROOT = pathlib.Path(__file__).resolve().parent / "api"
ROOT.mkdir(exist_ok=True)

SECTIONS = [
    ("survml.core", "Classical estimators", "Weighted Kaplan-Meier, Nelson-Aalen, Aalen-Johansen, log-rank tests, bootstrap bands."),
    ("survml.distributions", "Lifetime distributions", "Weibull, exponential, log-normal and log-logistic models for weighted censored data."),
    ("survml.mixture", "Mixtures of local survival models", "Cluster-weighted mixtures fitted by EM, model selection and fuzzy rules."),
    ("survml.patterns", "Pattern mining", "Frequent itemsets, frequent sequences with time stamps, sequential rules."),
    ("survml.itemsets", "Itemsets and competing risks", "Rules from triggering events to competing outcomes and cumulative incidences."),
    ("survml.sequences", "Time-dependent confidences", "Frequent sequences and sequential rules with confidence functions."),
    ("survml.changeover", "Root causes of durations", "Cox regression with factors, tests and excess durations."),
    ("survml.competing", "Fine-Gray regression", "Proportional subdistribution hazards model."),
    ("survml.pseudo", "Pseudo-observations", "Jackknife pseudo-observations and GEE regression."),
    ("survml.restricted", "Restricted means", "RMST with variance, two-sample tests, restricted mean time lost."),
    ("survml.cure", "Mixture cure models", "Logistic-Weibull mixture cure model fitted by EM."),
    ("survml.stacking", "Survival stacking", "Classifiers as discrete-time survival models."),
    ("survml.conformal", "Conformal bounds", "Lower prediction bounds with fixed and adaptive cut-offs."),
    ("survml.metrics", "Metrics", "Concordance, IPCW Brier score, D-calibration."),
    ("survml.simulate", "Simulated data", "Generators with known truth."),
    ("survml.datasets", "Data sets", "Verified loaders of public survival data."),
    ("survml.viz", "Static visualizations", "Survival curves, mixtures, memberships, confidence functions, forest plots."),
]


def kind(obj):
    if inspect.isclass(obj):
        return "class"
    if callable(obj):
        return "function"
    return "data"


def main():
    index = ["API reference", "=" * 13, "",
             "The public API of ``survml`` by module. Event codes are 0 for censoring and 1, 2, ... for the causes; "
             "covariates are NumPy arrays or pandas DataFrames. "
             "The notation is the one of the :doc:`book <../book>`.", "",
             ".. toctree::", "   :maxdepth: 1", ""]
    for modname, title, blurb in SECTIONS:
        mod = importlib.import_module(modname)
        names = list(getattr(mod, "__all__", []))
        if not names:
            names = [k for k, v in vars(mod).items() if not k.startswith("_") and (inspect.isclass(v) or inspect.isfunction(v))
                     and getattr(v, "__module__", "") == modname]
        classes = [n for n in names if kind(getattr(mod, n)) == "class"]
        funcs = [n for n in names if kind(getattr(mod, n)) == "function"]
        data = [n for n in names if kind(getattr(mod, n)) == "data"]
        slug = modname.split(".")[-1]
        lines = [f"{title}", "=" * len(title), "", f".. currentmodule:: {modname}", "",
                 f".. automodule:: {modname}", "   :no-members:", "", blurb, ""]
        for heading, items, tmpl in [("Classes", classes, "autosummary/class.rst"),
                                     ("Functions", funcs, "autosummary/function.rst"), ("Constants", data, None)]:
            if not items:
                continue
            lines += [heading, "-" * len(heading), "", ".. autosummary::", "   :toctree: generated/"]
            if tmpl:
                lines.append(f"   :template: {tmpl}")
            lines.append("")
            lines += [f"   {n}" for n in items]
            lines.append("")
        (ROOT / f"{slug}.rst").write_text("\n".join(lines))
        index.append(f"   {slug}")
    (ROOT / "index.rst").write_text("\n".join(index) + "\n")
    print("api pages written")


if __name__ == "__main__":
    main()
