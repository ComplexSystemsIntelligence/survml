"""survml — integrated survival analysis and machine learning in Python.

The package implements the integrated algorithms of Csalódi and Abonyi and
recent survival methods that have no Python implementation elsewhere, on top
of a small set of classical estimators:

* classical building blocks with weights: Kaplan–Meier, Nelson–Aalen,
  Aalen–Johansen, weighted log-rank tests (:mod:`survml.core`);
* cluster-weighted mixtures of local Weibull (and other) survival models with
  Gaussian and categorical gates, fitted by EM, read as Takagi–Sugeno fuzzy
  rules (:mod:`survml.mixture`, :mod:`survml.distributions`);
* frequent itemset-based association rules and cumulative incidence functions
  of competing risks (:mod:`survml.itemsets`);
* time-dependent confidences of frequent sequences and sequential rules, with
  bootstrap bands and a censoring-aware estimator (:mod:`survml.sequences`,
  :mod:`survml.patterns`);
* root causes of long durations by Cox regression (:mod:`survml.changeover`);
* Fine–Gray competing-risks regression (:mod:`survml.competing`),
  pseudo-observation regression (:mod:`survml.pseudo`), restricted mean
  survival and time lost (:mod:`survml.restricted`), mixture cure models
  (:mod:`survml.cure`), survival stacking (:mod:`survml.stacking`),
  conformal lower prediction bounds with fixed and adaptive cut-offs
  (:mod:`survml.conformal`);
* metrics (:mod:`survml.metrics`), public data sets (:mod:`survml.datasets`),
  simulators with known truth (:mod:`survml.simulate`) and plots (:mod:`survml.viz`).
"""

from . import (
    changeover,
    competing,
    conformal,
    core,
    cure,
    datasets,
    distributions,
    itemsets,
    metrics,
    mixture,
    patterns,
    pseudo,
    restricted,
    sequences,
    simulate,
    stacking,
    viz,
)
from ._version import __version__
from .changeover import DurationRootCause
from .competing import FineGray
from .conformal import CensoringModel, ConformalSurvival
from .core import AalenJohansen, KaplanMeier, NelsonAalen, bootstrap_band, logrank_test, pairwise_logrank
from .cure import MixtureCure
from .itemsets import PeriodItemsetSurvival, discrete_cif
from .metrics import brier_score, concordance_index, d_calibration, integrated_brier_score, uno_concordance
from .mixture import ClusterWeightedSurvival, select_n_components
from .patterns import build_traces, frequent_itemsets, frequent_sequences, sequential_rules
from .pseudo import PseudoRegression, pseudo_observations
from .restricted import rmst, rmst_test, rmtl
from .sequences import FrequentSequenceSurvival, SequentialRuleSurvival
from .stacking import SurvivalStacking

__all__ = [
    "__version__",
    "KaplanMeier", "NelsonAalen", "AalenJohansen", "logrank_test", "pairwise_logrank", "bootstrap_band",
    "ClusterWeightedSurvival", "select_n_components",
    "PeriodItemsetSurvival", "discrete_cif",
    "FrequentSequenceSurvival", "SequentialRuleSurvival",
    "frequent_itemsets", "frequent_sequences", "sequential_rules", "build_traces",
    "DurationRootCause", "FineGray", "PseudoRegression", "pseudo_observations",
    "rmst", "rmst_test", "rmtl", "MixtureCure", "SurvivalStacking", "ConformalSurvival", "CensoringModel",
    "concordance_index", "uno_concordance", "brier_score", "integrated_brier_score", "d_calibration",
    "changeover", "competing", "conformal", "core", "cure", "datasets", "distributions", "itemsets", "metrics",
    "mixture", "patterns", "pseudo", "restricted", "sequences", "simulate", "stacking", "viz",
]
