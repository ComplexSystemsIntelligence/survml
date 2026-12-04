"""Build notebooks/survml_tour.ipynb (the Colab tour of the package)."""
import os

import nbformat as nbf

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "notebooks", "survml_tour.ipynb")
md, code = nbf.v4.new_markdown_cell, nbf.v4.new_code_cell
cells = [
    md("# A tour of survml — integrated survival analysis and machine learning\n\n"
       "[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)]"
       "(https://colab.research.google.com/github/ComplexSystemsIntelligence/survml/blob/main/notebooks/survml_tour.ipynb)\n\n"
       "This notebook runs one example of every family of methods on public data: mixtures of local Weibull models "
       "read as fuzzy rules, itemset-based cumulative incidence of competing outcomes, time-dependent confidences of "
       "patient pathways, Fine–Gray regression, a mixture cure model, survival stacking and conformal lower bounds. "
       "The theory is in the companion book (https://complexsystemsintelligence.github.io/survml/book.html)."),
    code("%pip install -q survml"),
    code("import numpy as np, pandas as pd, matplotlib.pyplot as plt\nimport survml as sm\n"
         "from survml import datasets, viz\nprint(sm.__version__)"),
    md("## 1. Local survival models of breast cancer patients\n\nA cluster-weighted Weibull mixture with Gaussian "
       "gates for the continuous and categorical gates for the discrete variables, fitted by EM."),
    code("rot = datasets.load_rotterdam()\nt, e = rot.rfs_time / 365.25, rot.rfs_event\n"
         "Xc = pd.DataFrame({'age': rot.age, 'log_pgr': np.log1p(rot.pgr), 'log_er': np.log1p(rot.er)})\n"
         "Xd = pd.DataFrame({'grade': rot.grade.astype(str), 'size': rot['size'],\n"
         "                   'nodes': pd.cut(rot.nodes, [-1, 0, 3, 100], labels=['0', '1-3', '4+']).astype(str),\n"
         "                   'chemo': rot.chemo.astype(str)})\n"
         "mix = sm.ClusterWeightedSurvival(4, reg_covar=0.02, n_init=5, random_state=0).fit(t, e, Xc, Xd)\n"
         "print(mix.summary().round(2))\nfor r in mix.to_rules():\n    print(r)\nviz.plot_mixture(mix); plt.show()"),
    md("## 2. Abnormal findings and competing outcomes (PBC)"),
    code("ev, out = datasets.pbcseq_periods()\n"
         "pis = sm.PeriodItemsetSurvival(0.05, 3, cumulative=True).fit(ev, out, cause_names={1: 'death', 2: 'transplant'})\n"
         "print(pis.top_rules(1, 5)[['period', 'antecedent', 'support', 'confidence', 'lift']])\n"
         "cif, pattern, n = pis.predict_cif({1: {'bilirubin>2', 'edema'}}, cause=1)\n"
         "viz.plot_pattern_cif({'all': pis.baseline_cif(1), f'bilirubin>2 & edema (n={n})': cif}); plt.show()"),
    md("## 3. Time-dependent confidences of pathways after transplantation"),
    code("log, end, patients = datasets.load_ebmt4()\n"
         "seq = sm.FrequentSequenceSurvival(0.03, 4, terminal=['death']).fit(log, end=end)\nprint(seq.rules_.head(8))\n"
         "cf = seq.confidence_function(('recovery', 'relapse'), grid=range(0, 2001, 20), n_boot=100, random_state=0)\n"
         "viz.plot_confidence_function({'recovery → relapse': cf}); plt.show()"),
    md("## 4. Fine–Gray regression (MGUS)"),
    code("mg = datasets.load_mgus2().dropna(subset=['hgb', 'creat', 'mspike'])\n"
         "fg = sm.FineGray(cause=1).fit(mg[['age', 'male', 'hgb', 'creat', 'mspike']], mg.etime, mg.event)\nfg.summary_.round(3)"),
    md("## 5. A cured fraction after melanoma surgery"),
    code("mel = datasets.load_melanoma()\n"
         "cure = sm.MixtureCure().fit(mel.years, mel.event, Z=mel[['thickness', 'ulcer']], X=mel[['thickness', 'ulcer']])\n"
         "print(cure.summary_.round(3)); viz.plot_cure(cure, mel.years, mel.event); plt.show()"),
    md("## 6. Conformal lower bounds of the time to withdrawal (Open University)"),
    code("w = datasets.oulad_withdrawal('BBB')\n"
         "X = w[['score_first', 'credits', 'prev_attempts', 'imd', 'female', 'higher_ed']].join(\n"
         "    pd.get_dummies(w.code_presentation, prefix='pres', drop_first=True).astype(float))\n"
         "cs = sm.ConformalSurvival(alpha=0.1, method='fixed', random_state=1).fit(X, w.time, w.event, w.censor_time)\n"
         "L = cs.predict(X)\nprint('median lower bound (days):', np.median(L))"),
]
nb = nbf.v4.new_notebook(cells=cells, metadata={"kernelspec": {"name": "python3", "display_name": "Python 3"}})
os.makedirs(os.path.dirname(OUT), exist_ok=True)
nbf.write(nb, OUT)
print("wrote", OUT)
