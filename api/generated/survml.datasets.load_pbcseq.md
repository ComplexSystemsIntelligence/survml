> Mayo Clinic primary biliary cholangitis, sequential visits (312 patients; Murtaugh et al., 1994).

Source: https://complexsystemsintelligence.github.io/survml/api/generated/survml.datasets.load_pbcseq.html

# survml.datasets.load_pbcseq

survml.datasets.load_pbcseq(*home=None*, *as_log=True*)[[source]](https://complexsystemsintelligence.github.io/survml/_modules/survml/datasets.html#load_pbcseq)

Mayo Clinic primary biliary cholangitis, sequential visits (312 patients; Murtaugh et al., 1994).

With `as_log=True` returns `(log,end,patients)`: the event log of the *first* visit (days since enrolment) at which each abnormal finding was recorded (ascites, hepatomegaly, spiders, edema, bilirubin > 2 mg/dl, albumin < 3.5 g/dl, prothrombin time > 11 s, platelets < 150, histologic stage 4) followed by `death` or `transplant`; the end of follow-up; and the patients’ treatment, sex and age.

## Examples using `survml.datasets.load_pbcseq`

!

[Sequential rules of abnormal findings (PBC)](https://complexsystemsintelligence.github.io/survml/auto_examples/04_sequences/plot_02_pbc_rules.html)

Sequential rules of abnormal findings (PBC)
