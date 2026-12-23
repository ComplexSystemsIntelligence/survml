survml: integrated survival analysis and machine learning
=========================================================

.. image:: _static/banner.png
   :alt: survml
   :class: fc-banner

**survml** integrates survival analysis with machine learning. Survival
analysis says how long it takes until an event; the integrated methods say
which groups behave differently, which combinations of earlier events trigger
an outcome, which pathway leads where and how fast, and what makes a process
step long. The package implements the methods of the Complex Systems
Intelligence group of the University of Pannonia, generalizes them to
censored data, and adds recent survival methods that have no Python
implementation elsewhere. Every method is demonstrated on public data.

.. grid:: 1 2 2 3
   :gutter: 3

   .. grid-item-card:: Classical building blocks
      :link: api/core
      :link-type: doc

      Weighted Kaplan–Meier, Nelson–Aalen and Aalen–Johansen estimators,
      log-rank tests with Fleming–Harrington weights, bootstrap bands.

   .. grid-item-card:: Mixtures of local models
      :link: api/mixture
      :link-type: doc

      Cluster-weighted Weibull mixtures with Gaussian and categorical gates,
      EM with censoring, AIC/BIC, Takagi–Sugeno fuzzy rules.

   .. grid-item-card:: Itemsets and competing risks
      :link: api/itemsets
      :link-type: doc

      Frequent itemsets of triggering events per period, rules to competing
      outcomes, cumulative incidences of patterns.

   .. grid-item-card:: Time-dependent confidences
      :link: api/sequences
      :link-type: doc

      Frequent sequences and sequential rules whose confidences are functions
      of time, with bootstrap bands and censoring-aware estimates.

   .. grid-item-card:: Competing-risks regression
      :link: api/competing
      :link-type: doc

      Fine–Gray regression, pseudo-observations, restricted mean time lost.

   .. grid-item-card:: Beyond the classical toolbox
      :link: api/conformal
      :link-type: doc

      RMST tests, mixture cure models, survival stacking, conformal lower
      prediction bounds, concordance, Brier score, D-calibration.

   .. grid-item-card:: Root causes of durations
      :link: api/changeover
      :link-type: doc

      Cox regression of setup and process times with factor tests and excess
      durations.

   .. grid-item-card:: Example gallery
      :link: auto_examples/index
      :link-type: doc

      One worked example per method on public data, runnable as notebooks.

   .. grid-item-card:: The book
      :link: book
      :link-type: doc

      *Integrated Survival Analysis and Machine Learning in Python* — the
      theory behind every function (PDF, CC BY 4.0).

.. code-block:: bash

   pip install survml

.. toctree::
   :maxdepth: 1
   :hidden:

   installation
   auto_examples/index
   api/index
   book
   software
   choosing
   citing
   changelog
