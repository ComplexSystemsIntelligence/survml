> Public data sets of the examples and the book, downloaded once and verified. Every loader fetches a public file into a local folder (SURVML_DATA or ~/.cache/survml), checks its SHA-256 and returns tidy pandas tables.

Source: https://complexsystemsintelligence.github.io/survml/api/datasets.html

# Data sets

Public data sets of the examples and the book, downloaded once and verified.

Every loader fetches a public file into a local folder (`SURVML_DATA` or `~/.cache/survml`), checks its SHA-256 and returns tidy pandas tables. The medical and reliability data come from the R packages `survival`, `mstate`, `asaur` and `MASS` through the Rdatasets collection ([https://vincentarelbundock.github.io/Rdatasets/](https://vincentarelbundock.github.io/Rdatasets/)); the education data is the Open University Learning Analytics Dataset (Kuzilek, Hlosta and Zdrahal, 2017, Sci. Data 4: 170171; CC BY 4.0) from the UCI repository.

| Loader | Use in survml |
|---|---|
| [`load_rotterdam()`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.datasets.load_rotterdam.html#survml.datasets.load_rotterdam) | cluster-weighted Weibull mixtures, stacking, conformal bounds |
| [`load_veteran()`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.datasets.load_veteran.html#survml.datasets.load_veteran) | RMST, stacking, mixtures with a discrete gate |
| [`load_melanoma()`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.datasets.load_melanoma.html#survml.datasets.load_melanoma) | mixture cure model |
| [`load_mgus2()`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.datasets.load_mgus2.html#survml.datasets.load_mgus2) | competing risks (Fine–Gray, pseudo-observations) |
| [`load_prostate_survival()`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.datasets.load_prostate_survival.html#survml.datasets.load_prostate_survival) | competing risks of prostate cancer (thesis ch. 3 analogue) |
| [`load_ebmt4()`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.datasets.load_ebmt4.html#survml.datasets.load_ebmt4) | patient pathways after transplantation (event log) |
| [`load_pbcseq()`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.datasets.load_pbcseq.html#survml.datasets.load_pbcseq) | sequential laboratory findings in PBC (event log, periods) |
| [`load_capacitor()`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.datasets.load_capacitor.html#survml.datasets.load_capacitor) | root causes of durations (accelerated life test) |
| [`load_oulad()`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.datasets.load_oulad.html#survml.datasets.load_oulad) | student withdrawal: periods, itemsets, Type I censoring |

Verified loaders of public survival data.

## Functions

| [`data_home`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.datasets.data_home.html#survml.datasets.data_home)([path]) | Folder of the downloaded files: `path`, `$SURVML_DATA`or `~/.cache/survml`. |
|---|---|
| [`fetch`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.datasets.fetch.html#survml.datasets.fetch)(url, filename[, sha256, home, verbose]) | Download `url` once into the data folder and verify its SHA-256 (a mismatch warns). |
| [`load_rotterdam`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.datasets.load_rotterdam.html#survml.datasets.load_rotterdam)([home]) | Rotterdam breast cancer cohort (2982 patients; Royston and Altman, 2013). |
| [`load_veteran`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.datasets.load_veteran.html#survml.datasets.load_veteran)([home]) | Veterans' Administration lung cancer trial (137 patients; Kalbfleisch and Prentice, 1980). |
| [`load_melanoma`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.datasets.load_melanoma.html#survml.datasets.load_melanoma)([home]) | Malignant melanoma after surgery (205 patients, Odense; Andersen et al., 1993). |
| [`load_mgus2`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.datasets.load_mgus2.html#survml.datasets.load_mgus2)([home]) | Monoclonal gammopathy (1384 patients, Mayo Clinic; Kyle et al., 2002). |
| [`load_prostate_survival`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.datasets.load_prostate_survival.html#survml.datasets.load_prostate_survival)([home]) | Prostate cancer patients from SEER (14294; Lu-Yao et al., 2009), via the asaur package. |
| [`load_ebmt4`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.datasets.load_ebmt4.html#survml.datasets.load_ebmt4)([home, as_log]) | Patient pathways after allogeneic stem cell transplantation (2279 patients, EBMT; de Wreede et al., 2011). |
| [`load_pbcseq`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.datasets.load_pbcseq.html#survml.datasets.load_pbcseq)([home, as_log]) | Mayo Clinic primary biliary cholangitis, sequential visits (312 patients; Murtaugh et al., 1994). |
| [`load_capacitor`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.datasets.load_capacitor.html#survml.datasets.load_capacitor)([home]) | Accelerated life test of 64 glass capacitors at 4 voltages × 2 temperatures (Meeker and Escobar, 1998). |
| [`load_oulad`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.datasets.load_oulad.html#survml.datasets.load_oulad)([home]) | Open University Learning Analytics Dataset (32 593 registrations, 22 module presentations). |
| [`oulad_withdrawal`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.datasets.oulad_withdrawal.html#survml.datasets.oulad_withdrawal)([modules, home, data]) | Time to withdrawal of the students who started a module presentation (Type I censoring). |
| [`oulad_periods`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.datasets.oulad_periods.html#survml.datasets.oulad_periods)([module, presentation, ...]) | OULAD as periods of `period_days` for [`PeriodItemsetSurvival`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.itemsets.PeriodItemsetSurvival.html#survml.itemsets.PeriodItemsetSurvival). |
| [`oulad_event_log`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.datasets.oulad_event_log.html#survml.datasets.oulad_event_log)([module, presentation, ...]) | OULAD as an event log: assessment results and withdrawal with days since the module start. |
| [`pbcseq_periods`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.datasets.pbcseq_periods.html#survml.datasets.pbcseq_periods)([period_days, home]) | PBC visits as yearly periods for [`PeriodItemsetSurvival`](https://complexsystemsintelligence.github.io/survml/api/generated/survml.itemsets.PeriodItemsetSurvival.html#survml.itemsets.PeriodItemsetSurvival). |
