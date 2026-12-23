> survml requires Python 3.10 or newer and depends on NumPy, SciPy, pandas, matplotlib, scikit-learn and lifelines.

Source: https://complexsystemsintelligence.github.io/survml/installation.html

# Installation

`survml` requires Python 3.10 or newer and depends on NumPy, SciPy, pandas, matplotlib, scikit-learn and lifelines.

```bash
pip install survml

```

The public data sets of the examples are downloaded on first use into `~/.cache/survml` (or `$SURVML_DATA`) and verified by their SHA-256.

## From source

```bash
git clone https://github.com/ComplexSystemsIntelligence/survml.git
cd survml
pip install -e ".[dev]"
pytest

```

## Building the documentation and the book

```bash
python docs/build_api_pages.py
sphinx-build -b html docs docs/_build/html      # executes every gallery example
python book/build_figures.py                    # figures of the book from the examples
python book/build_api_appendix.py && python book/build_examples_appendix.py
cd book && xelatex main && bibtex main && xelatex main && xelatex main
                                                # TeX Live with fontspec and the IBM Plex Serif,
                                                # IBM Plex Math, IBM Plex Mono and Raleway fonts

```
