r"""Public data sets of the examples and the book, downloaded once and verified.

Every loader fetches a public file into a local folder (``SURVML_DATA`` or
``~/.cache/survml``), checks its SHA-256 and returns tidy pandas tables. The
medical and reliability data come from the R packages ``survival``, ``mstate``,
``asaur`` and ``MASS`` through the Rdatasets collection
(https://vincentarelbundock.github.io/Rdatasets/); the education data is the
Open University Learning Analytics Dataset (Kuzilek, Hlosta and Zdrahal, 2017,
Sci. Data 4: 170171; CC BY 4.0) from the UCI repository.

==================================  ============================================================
Loader                              Use in survml
==================================  ============================================================
:func:`load_rotterdam`              cluster-weighted Weibull mixtures, stacking, conformal bounds
:func:`load_veteran`                RMST, stacking, mixtures with a discrete gate
:func:`load_melanoma`               mixture cure model
:func:`load_mgus2`                  competing risks (Fine–Gray, pseudo-observations)
:func:`load_prostate_survival`      competing risks of prostate cancer (thesis ch. 3 analogue)
:func:`load_ebmt4`                  patient pathways after transplantation (event log)
:func:`load_pbcseq`                 sequential laboratory findings in PBC (event log, periods)
:func:`load_capacitor`              root causes of durations (accelerated life test)
:func:`load_oulad`                  student withdrawal: periods, itemsets, Type I censoring
==================================  ============================================================
"""

from __future__ import annotations

import hashlib
import io
import os
import shutil
import sys
import urllib.request
import warnings
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

__all__ = ["data_home", "fetch", "load_rotterdam", "load_veteran", "load_melanoma", "load_mgus2",
           "load_prostate_survival", "load_ebmt4", "load_pbcseq", "load_capacitor", "load_oulad",
           "oulad_withdrawal", "oulad_periods", "oulad_event_log", "pbcseq_periods"]

_RD = "https://raw.githubusercontent.com/vincentarelbundock/Rdatasets/master/csv/"
_FILES = {
    "rotterdam": ("survival/rotterdam.csv", "62703670d3be5d49c5476fb7131b020bdca9f1c25bb4522fd6abe8f9dab61f1b"),
    "veteran": ("survival/veteran.csv", "3fba5cb9b15a10ab94d54e28b54d2c39d95c27b0fcff1c57aee0eb7edfd93950"),
    "mgus2": ("survival/mgus2.csv", "5138ec8d8477f031f60e475c11b4fa6b048b1544682afb4fb675af74a5551567"),
    "prostateSurvival": ("asaur/prostateSurvival.csv",
                         "a992eb03dc5642145e76cb632dde0578c523b535d27b941722739fd89449d470"),
    "ebmt4": ("mstate/ebmt4.csv", "6ccb89ff15db31acd7ad54cdf95393d72fa6babd43ad6a50b032b1d86157ca00"),
    "pbcseq": ("survival/pbcseq.csv", "03aca2f2e449c388b14ec130383654a09d91240f85f935ce364d206c8e848aed"),
    "capacitor": ("survival/capacitor.csv", "4b57443c4ff8855fcc6c746f6f2c003c1ea2790dff898e75d7bfae9546141da4"),
    "Melanoma": ("MASS/Melanoma.csv", "a88058334680d06bb9bac458ca806f1eb67c57109a2107f4d11a4aef7476baa6"),
}
_OULAD_URL = "https://archive.ics.uci.edu/static/public/349/open+university+learning+analytics+dataset.zip"
_OULAD_SHA = "f2ed1902616c1fe8d2824d872c0b7d2d72be435bf0124d077044fe4be2c6d3e4"


def data_home(path: str | None = None) -> Path:
    """Folder of the downloaded files: ``path``, ``$SURVML_DATA`` or ``~/.cache/survml``."""
    p = Path(path or os.environ.get("SURVML_DATA") or Path.home() / ".cache" / "survml").expanduser()
    p.mkdir(parents=True, exist_ok=True)
    return p


def _sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch(url: str, filename: str, sha256: str | None = None, home: str | None = None,
          verbose: bool = True) -> Path:
    """Download ``url`` once into the data folder and verify its SHA-256 (a mismatch warns)."""
    target = data_home(home) / filename
    if not target.exists():
        if verbose:
            print(f"[survml] downloading {url}", file=sys.stderr)
        tmp = target.with_suffix(target.suffix + ".part")
        with urllib.request.urlopen(url, timeout=300) as r, open(tmp, "wb") as fh:
            shutil.copyfileobj(r, fh)
        tmp.replace(target)
    if sha256 is not None and _sha256(target) != sha256:
        warnings.warn(f"{target.name}: SHA-256 differs from the file used in the book; results may differ",
                      stacklevel=2)
    return target


def _rdataset(key: str, home=None) -> pd.DataFrame:
    path, sha = _FILES[key]
    f = fetch(_RD + path, key + ".csv", sha, home)
    df = pd.read_csv(f)
    return df.drop(columns=[c for c in ("rownames",) if c in df.columns])


# ----------------------------------------------------------------------------- medical and technical
def load_rotterdam(home=None) -> pd.DataFrame:
    """Rotterdam breast cancer cohort (2982 patients; Royston and Altman, 2013).

    Adds the relapse-free survival outcome used in the examples: ``rfs_time``
    (days to recurrence or death, whichever comes first) and ``rfs_event``,
    and ``size_mm`` (midpoint of the size class: ≤20 → 10, 20–50 → 35, >50 → 60).
    """
    df = _rdataset("rotterdam", home)
    rec = df["recur"] == 1
    df["rfs_time"] = np.where(rec, df["rtime"], df["dtime"]).astype(float)
    df["rfs_event"] = (rec | (df["death"] == 1)).astype(int)
    df["size_mm"] = df["size"].map({"<=20": 10.0, "20-50": 35.0, ">50": 60.0})
    return df


def load_veteran(home=None) -> pd.DataFrame:
    """Veterans' Administration lung cancer trial (137 patients; Kalbfleisch and Prentice, 1980)."""
    df = _rdataset("veteran", home)
    df["treatment"] = df["trt"].map({1: "standard", 2: "test"})
    return df


def load_melanoma(home=None) -> pd.DataFrame:
    """Malignant melanoma after surgery (205 patients, Odense; Andersen et al., 1993).

    ``event`` = 1 for death from melanoma, ``cause`` = 1 melanoma, 2 other
    death, 0 alive (censored); ``time`` in years.
    """
    df = _rdataset("Melanoma", home)
    df["cause"] = df["status"].map({1: 1, 2: 0, 3: 2})
    df["event"] = (df["cause"] == 1).astype(int)
    df["years"] = df["time"] / 365.25
    return df


def load_mgus2(home=None) -> pd.DataFrame:
    """Monoclonal gammopathy (1384 patients, Mayo Clinic; Kyle et al., 2002).

    Competing risks: ``etime`` (months) and ``event`` = 1 progression to a plasma
    cell malignancy (PCM), 2 death before progression, 0 censored.
    """
    df = _rdataset("mgus2", home)
    pcm = df["pstat"] == 1
    df["etime"] = np.where(pcm, df["ptime"], df["futime"]).astype(float)
    df["event"] = np.where(pcm, 1, np.where(df["death"] == 1, 2, 0))
    df["male"] = (df["sex"] == "M").astype(int)
    return df


def load_prostate_survival(home=None) -> pd.DataFrame:
    """Prostate cancer patients from SEER (14294; Lu-Yao et al., 2009), via the asaur package.

    ``status``: 0 censored, 1 death from prostate cancer, 2 death from other causes;
    ``survTime`` in months.
    """
    return _rdataset("prostateSurvival", home)


def load_capacitor(home=None) -> pd.DataFrame:
    """Accelerated life test of 64 glass capacitors at 4 voltages × 2 temperatures (Meeker and Escobar, 1998)."""
    df = _rdataset("capacitor", home)
    df["temperature"] = df["temperature"].astype(str) + "C"
    df["voltage"] = df["voltage"].astype(str) + "V"
    return df


def load_ebmt4(home=None, as_log: bool = True):
    """Patient pathways after allogeneic stem cell transplantation (2279 patients, EBMT; de Wreede et al., 2011).

    With ``as_log=True`` returns ``(log, end, patients)``: an event log of
    ``recovery`` (platelet recovery), ``aGvHD`` (acute graft-versus-host
    disease), ``relapse`` and ``death`` with days since transplantation; the
    end of observation of every patient; and the patient covariates
    (``year``, ``agecl``, ``proph``, ``match``).
    """
    df = _rdataset("ebmt4", home)
    if not as_log:
        return df
    rows = []
    for _, r in df.iterrows():
        for col, name in (("rec", "recovery"), ("ae", "aGvHD"), ("rel", "relapse"), ("srv", "death")):
            if r[f"{col}.s"] == 1:
                rows.append((int(r["id"]), name, float(r[col])))
    log = pd.DataFrame(rows, columns=["case", "event", "time"])
    end = df.set_index("id")["srv"].astype(float)
    patients = df.set_index("id")[["year", "agecl", "proph", "match"]]
    return log, end, patients


_PBC_FINDINGS = {
    "ascites": lambda d: d["ascites"] == 1,
    "hepatomegaly": lambda d: d["hepato"] == 1,
    "spiders": lambda d: d["spiders"] == 1,
    "edema": lambda d: d["edema"] > 0,
    "bilirubin>2": lambda d: d["bili"] > 2,
    "albumin<3.5": lambda d: d["albumin"] < 3.5,
    "protime>11": lambda d: d["protime"] > 11,
    "platelets<150": lambda d: d["platelet"] < 150,
    "stage4": lambda d: d["stage"] == 4,
}


def load_pbcseq(home=None, as_log: bool = True):
    """Mayo Clinic primary biliary cholangitis, sequential visits (312 patients; Murtaugh et al., 1994).

    With ``as_log=True`` returns ``(log, end, patients)``: the event log of the
    *first* visit (days since enrolment) at which each abnormal finding was
    recorded (ascites, hepatomegaly, spiders, edema, bilirubin > 2 mg/dl,
    albumin < 3.5 g/dl, prothrombin time > 11 s, platelets < 150, histologic
    stage 4) followed by ``death`` or ``transplant``; the end of follow-up; and
    the patients' treatment, sex and age.
    """
    df = _rdataset("pbcseq", home)
    if not as_log:
        return df
    rows = []
    for name, rule in _PBC_FINDINGS.items():
        hit = df[rule(df).fillna(False).astype(bool)]
        first = hit.groupby("id")["day"].min()
        rows += [(int(i), name, float(t)) for i, t in first.items()]
    pt = df.groupby("id").first()
    for i, r in pt.iterrows():
        if r["status"] == 2:
            rows.append((int(i), "death", float(r["futime"])))
        elif r["status"] == 1:
            rows.append((int(i), "transplant", float(r["futime"])))
    log = pd.DataFrame(rows, columns=["case", "event", "time"]).sort_values(["case", "time"]).reset_index(drop=True)
    end = pt["futime"].astype(float)
    patients = pt[["trt", "sex", "age"]].copy()
    return log, end, patients


def pbcseq_periods(period_days: float = 365.25, home=None):
    """PBC visits as yearly periods for :class:`~survml.itemsets.PeriodItemsetSurvival`.

    Returns ``(events, outcomes)``: the abnormal findings recorded at visits in
    every period (``subject``, ``period``, ``item``), and per patient the last
    period at risk with ``cause`` 1 = death, 2 = transplant, 0 = censored.
    """
    df = _rdataset("pbcseq", home)
    df["period"] = (df["day"] // period_days).astype(int) + 1
    ev = []
    for name, rule in _PBC_FINDINGS.items():
        hit = df[rule(df).fillna(False).astype(bool)]
        ev.append(pd.DataFrame({"subject": hit["id"], "period": hit["period"], "item": name}))
    events = pd.concat(ev).drop_duplicates().reset_index(drop=True)
    pt = df.groupby("id").first()
    out = pd.DataFrame({"subject": pt.index, "time": (pt["futime"] // period_days).astype(int) + 1,
                        "cause": pt["status"].map({0: 0, 1: 2, 2: 1}).to_numpy()})
    return events, out


# ----------------------------------------------------------------------------- OULAD
def load_oulad(home=None) -> dict:
    """Open University Learning Analytics Dataset (32 593 registrations, 22 module presentations).

    Returns a dict of DataFrames: ``courses``, ``assessments``,
    ``studentAssessment``, ``studentInfo``, ``studentRegistration`` (the large
    click-stream tables are not loaded). Downloaded once (≈47 MB).
    """
    f = fetch(_OULAD_URL, "oulad.zip", _OULAD_SHA, home)
    out = {}
    with zipfile.ZipFile(f) as z:
        for name in ("courses", "assessments", "studentAssessment", "studentInfo", "studentRegistration"):
            with z.open(f"{name}.csv") as fh:
                out[name] = pd.read_csv(io.TextIOWrapper(fh, encoding="utf-8"), na_values=["?"])
    return out


def oulad_withdrawal(modules=None, home=None, data: dict | None = None) -> pd.DataFrame:
    """Time to withdrawal of the students who started a module presentation (Type I censoring).

    One row per registration with ``time`` (days from the module start to
    unregistration, or to the end of the presentation), ``event`` (1 =
    withdrawal), ``censor_time`` (the length of the presentation, known for
    every student), ``outcome`` (``withdrawn``/``fail``/``pass``) and the
    student covariates, among them ``score_first`` (score of the first
    assessment, 0 if not submitted) and ``credits``.
    """
    d = data or load_oulad(home)
    info = d["studentInfo"].merge(d["studentRegistration"], on=["code_module", "code_presentation", "id_student"])
    info = info.merge(d["courses"], on=["code_module", "code_presentation"])
    if modules is not None:
        info = info[info["code_module"].isin(list(np.atleast_1d(modules)))]
    info = info[~(info["date_unregistration"] <= 0)]  # withdrew before the start
    L = info["module_presentation_length"].astype(float)
    wd = info["date_unregistration"].notna()
    info = info.assign(time=np.where(wd, info["date_unregistration"].clip(lower=1), L).astype(float),
                       event=wd.astype(int), censor_time=L,
                       outcome=np.where(wd, "withdrawn", np.where(info["final_result"] == "Fail", "fail", "pass")))
    # first assessment of the presentation
    a = d["assessments"].dropna(subset=["date"]).sort_values("date")
    first = a[a["assessment_type"] != "Exam"].groupby(["code_module", "code_presentation"]).first()["id_assessment"]
    sa = d["studentAssessment"].set_index(["id_assessment", "id_student"])["score"]
    key = list(zip(info.set_index(["code_module", "code_presentation"]).index.map(first.get), info["id_student"]))
    info["score_first"] = [float(sa.get(k, 0.0)) if k[0] is not None else np.nan for k in key]
    info["score_first"] = info["score_first"].fillna(0.0)
    info["credits"] = info["studied_credits"].astype(float)
    info["prev_attempts"] = info["num_of_prev_attempts"].astype(float)
    info["female"] = (info["gender"] == "F").astype(int)
    info["higher_ed"] = info["highest_education"].isin(["HE Qualification", "Post Graduate Qualification"]).astype(int)
    imd = info["imd_band"].str.extract(r"(\d+)")[0].astype(float)
    info["imd"] = imd.fillna(imd.median())
    return info.reset_index(drop=True)


def oulad_periods(module: str = "BBB", presentation: str | None = None, period_days: int = 28,
                  pass_mark: float = 40.0, home=None, data: dict | None = None):
    """OULAD as periods of ``period_days`` for :class:`~survml.itemsets.PeriodItemsetSurvival`.

    Triggering events of a student in a period are the assessments due in it
    that were failed (``fail:<type><k>``, score below ``pass_mark``) or not
    submitted (``missed:<type><k>``). Outcomes: 1 = withdrawal (in the period of
    unregistration), 2 = fail and 3 = pass at the end of the presentation.
    Returns ``(events, outcomes, cause_names)``.
    """
    d = data or load_oulad(home)
    w = oulad_withdrawal(module, data=d)
    if presentation is not None:
        w = w[w["code_presentation"] == presentation]
    a = d["assessments"]
    a = a[(a["code_module"] == module) & (a["assessment_type"] != "Exam")].dropna(subset=["date"]).copy()
    a = a.sort_values("date")
    a["label"] = a["assessment_type"] + (a.groupby(["code_presentation", "assessment_type"]).cumcount() + 1).astype(str)
    sa = d["studentAssessment"].merge(a[["id_assessment", "code_presentation", "date", "label"]], on="id_assessment")
    rows = []
    K = {}
    for _, s in w.iterrows():
        key = (s["code_presentation"], s["id_student"])
        last = int(np.ceil(s["time"] / period_days))
        K[key] = max(last, 1)
    subs = sa.set_index(["code_presentation", "id_student", "id_assessment"])["score"]
    for _, s in w.iterrows():
        pres, sid = s["code_presentation"], s["id_student"]
        for _, x in a[a["code_presentation"] == pres].iterrows():
            if x["date"] > s["time"]:
                continue
            k = int(np.ceil(max(x["date"], 1) / period_days))
            sc = subs.get((pres, sid, x["id_assessment"]), None)
            if sc is None or (isinstance(sc, float) and np.isnan(sc)):
                rows.append((f"{pres}:{sid}", k, f"missed:{x['label']}"))
            elif sc < pass_mark:
                rows.append((f"{pres}:{sid}", k, f"fail:{x['label']}"))
    events = pd.DataFrame(rows, columns=["subject", "period", "item"])
    code = {"withdrawn": 1, "fail": 2, "pass": 3}
    outcomes = pd.DataFrame({"subject": w["code_presentation"] + ":" + w["id_student"].astype(str),
                             "time": [K[(p, i)] for p, i in zip(w["code_presentation"], w["id_student"])],
                             "cause": w["outcome"].map(code).to_numpy()})
    return events, outcomes, {1: "withdrawal", 2: "fail", 3: "pass"}


def oulad_event_log(module: str = "BBB", presentation: str | None = None, pass_mark: float = 40.0,
                    home=None, data: dict | None = None):
    """OULAD as an event log: assessment results and withdrawal with days since the module start.

    Events: ``pass:<type>`` / ``fail:<type>`` per submitted assessment (first
    occurrence per type is what sequence mining sees), ``late`` for a
    submission after the deadline, ``withdrawal``. Returns ``(log, end, students)``.
    """
    d = data or load_oulad(home)
    w = oulad_withdrawal(module, data=d)
    if presentation is not None:
        w = w[w["code_presentation"] == presentation]
    a = d["assessments"]
    a = a[(a["code_module"] == module) & (a["assessment_type"] != "Exam")].dropna(subset=["date"])
    sa = d["studentAssessment"].merge(a[["id_assessment", "code_presentation", "assessment_type", "date"]],
                                      on="id_assessment")
    sa["case"] = sa["code_presentation"] + ":" + sa["id_student"].astype(str)
    w = w.assign(case=w["code_presentation"] + ":" + w["id_student"].astype(str))
    sa = sa[sa["case"].isin(set(w["case"]))]
    res = np.where(sa["score"] >= pass_mark, "pass:", "fail:") + sa["assessment_type"]
    log = [pd.DataFrame({"case": sa["case"], "event": res, "time": sa["date_submitted"].astype(float)})]
    late = sa[sa["date_submitted"] > sa["date"]]
    log.append(pd.DataFrame({"case": late["case"], "event": "late", "time": late["date_submitted"].astype(float)}))
    wd = w[w["event"] == 1]
    log.append(pd.DataFrame({"case": wd["case"], "event": "withdrawal", "time": wd["time"]}))
    log = pd.concat(log).sort_values(["case", "time"]).reset_index(drop=True)
    end = w.set_index("case")["time"]
    return log, end, w.set_index("case")
