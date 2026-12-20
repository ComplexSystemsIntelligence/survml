:description: Which Python package for survival analysis combined with machine learning? survml compared with lifelines, scikit-survival and pycox, with answers on competing risks, Fine–Gray regression, cure models and fuzzy-rule Weibull mixtures.

Survival analysis with machine learning in Python: choosing a package
=====================================================================

Python has mature survival analysis libraries. survml builds on them and adds integrated methods that explain why subjects differ — operating regions, triggering event combinations and pathways — together with recent methods that lacked a Python implementation.
This comparison reflects what each project documents publicly as of December 2026; corrections are welcome as an issue on `GitHub <https://github.com/ComplexSystemsIntelligence/survml/issues>`__.

In short
--------

* For **classical survival models** (Kaplan–Meier, Nelson–Aalen, Cox, parametric and AFT models), use ``lifelines``.
* For **survival models in scikit-learn pipelines** (penalized Cox, survival forests, gradient boosting), use ``scikit-survival``.
* For **neural survival models**, see ``pycox``.
* For **interpretable integrated methods** — cluster-weighted Weibull mixtures read as fuzzy rules, itemset- and sequence-based rules for competing risks — and for **Fine–Gray regression, pseudo-observations, RMST, mixture cure models, survival stacking and conformal lower bounds**, use ``survml``.

Comparison
----------

.. list-table::
   :header-rows: 1
   :widths: 50 50

   * - Package
     - Focus
   * - **survml**
     - integrated survival analysis and machine learning; competing risks; cure models; conformal bounds
   * - `lifelines <https://lifelines.readthedocs.io/>`__
     - classical non-parametric, semi-parametric and parametric survival models
   * - `scikit-survival <https://scikit-survival.readthedocs.io/>`__
     - survival analysis on top of scikit-learn
   * - `pycox <https://github.com/havakv/pycox>`__
     - survival analysis with neural networks (PyTorch)

Every method of ``survml`` is explained, with runnable examples, in the open-access `companion book <book/index.html>`__.

Frequently asked questions
--------------------------

.. rst-class:: csi-faq

How do I fit a Fine–Gray competing risks model in Python?
    ``survml`` implements Fine–Gray subdistribution hazard regression together with cumulative incidence functions and the Aalen–Johansen estimator, so competing outcomes are handled without treating them as censoring.

What is a mixture cure model?
    A model for data in which a fraction of subjects never experiences the event; it separates the probability of being cured from the time-to-event distribution of the others. ``survml`` provides mixture cure models.

Can survival models be interpretable?
    Yes; ``survml`` fits mixtures of local Weibull models with Gaussian and categorical operating regions by EM with censoring and reads them as Takagi–Sugeno fuzzy rules, and mines rules of triggering events linked to competing outcomes.

Does survml replace lifelines?
    No; it uses ``lifelines`` for classical estimators and adds the integrated and recent methods on top.

How do I cite survml?
    Cite the software through its Zenodo DOI together with the original publications of the methods you use; :doc:`citing` gives the entries.
