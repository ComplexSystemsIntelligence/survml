> Patient pathways after allogeneic stem cell transplantation (2279 patients, EBMT; de Wreede et al., 2011).

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.datasets.load_ebmt4.html

# survml.datasets.load_ebmt4

survml.datasets.load_ebmt4(*home=None*, *as_log=True*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/datasets.html#load_ebmt4)

Patient pathways after allogeneic stem cell transplantation (2279 patients, EBMT; de Wreede et al., 2011).

With `as_log=True` returns `(log,end,patients)`: an event log of `recovery` (platelet recovery), `aGvHD` (acute graft-versus-host disease), `relapse` and `death` with days since transplantation; the end of observation of every patient; and the patient covariates (`year`, `agecl`, `proph`, `match`).

## Examples using `survml.datasets.load_ebmt4`

!

[Time-dependent confidences of patient pathways after transplantation](https://complexsystemsintelligence.github.io/survml/auto_examples/04_sequences/plot_01_ebmt_sequences.html)

Time-dependent confidences of patient pathways after transplantation
