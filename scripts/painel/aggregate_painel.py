"""Aggregate the DATASUS Painel-Oncologia files (Snakemake script).

Input: POBR<year>.dbc in `$DATA/<painel.dataset>/Dados/` (one record per case = SUS card + ICD-10 code,
diagnosed by pathology and/or treated in the SUS; see the technical note in docs/). Each file is expanded
to a temporary .dbf, read, aggregated and discarded; only counts leave this script (no birth date, card
number or establishment; states are grouped into regions). Fields: ANO_DIAGN/ANOMES_DIA (diagnosis), UF_RESID (state of residence),
SEXO (F/M), IDADE (age at diagnosis, 999 = unknown), DIAG_DETH (3-character ICD-10), DIAGNOSTIC (01
malignant per Law 12.732 = C00-C97 except C44 and C73; 02 in situ; 03 uncertain behaviour; 04 C44 and
C73), TRATAMENTO (1 surgery, 2 chemotherapy, 3 radiotherapy, 4 chemo + radio, 5 no treatment recorded),
ESTADIAM (0-IV, 5 not applicable = surgery, 9 unknown), TEMPO_TRAT (sign + days from diagnosis to first
treatment; 99999 = no treatment).

Writes:
- data/painel_cases.tsv: year, region, sex, age_start (5-year groups, 80 = 80+), code, category, cases;
  C codes only (categories malignant and C44/C73); unknown age or sex left out (counted in the QC table);
- data/painel_cases_month.tsv: year, month, region, category, cases;
- results/painel_first_treatment.tsv (malignant cases only): year, region, code, treatment, stage, cases;
- results/painel_time_to_treatment.tsv (malignant cases only): year, region, code, days (interval
  class), cases. Interval classes follow the Painel rule: treatment up to 90 days before the pathology
  report counts as 0-30 days; earlier than that is "before diagnosis (> 90 days)";
- results/painel_qc.tsv: records per year and category, with unknown age, unknown sex and no treatment.
"""
import glob
import os
import sys
import tempfile

import numpy as np
import pandas as pd
from dbfread import DBF
from pyreaddbc import dbc2dbf

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
ufs = pd.read_csv(sm.input.ufs, sep="\t", dtype=str).set_index("uf")["region"]
COLS = ["ANO_DIAGN", "ANOMES_DIA", "UF_RESID", "SEXO", "IDADE", "DIAG_DETH", "DIAGNOSTIC", "TRATAMENTO",
        "ESTADIAM", "TEMPO_TRAT"]
CAT = {"01": "malignant", "02": "in situ", "03": "uncertain behaviour", "04": "C44 and C73"}
TREAT = {"1": "surgery", "2": "chemotherapy", "3": "radiotherapy", "4": "chemo + radiotherapy",
         "5": "no treatment recorded"}
STAGE = {"0": "0", "1": "I", "2": "II", "3": "III", "4": "IV", "5": "not applicable (surgery)", "9": "unknown"}


def days_class(t):
    t = t.str.strip()
    no = (t == "99999") | (t == "")
    sign = np.where(t.str[0] == "-", -1, 1)
    d = pd.to_numeric(t.str[1:], errors="coerce") * sign
    out = pd.Series("no treatment recorded", index=t.index)
    out[~no & (d < -90)] = "before diagnosis (> 90 days)"
    out[~no & (d >= -90) & (d <= 30)] = "0-30"
    out[~no & (d > 30) & (d <= 60)] = "31-60"
    out[~no & (d > 60) & (d <= 90)] = "61-90"
    out[~no & (d > 90) & (d <= 180)] = "91-180"
    out[~no & (d > 180)] = "> 180"
    return out


files = sorted(glob.glob(os.path.join(sm.params.dir, "POBR*.dbc")))
if [os.path.basename(f) for f in files] != sorted(os.path.basename(f) for f in sm.input.dbc):
    raise ValueError("The .dbc files on disk differ from the rule inputs; rerun the workflow")
if not files:
    raise FileNotFoundError(f"No POBR*.dbc in {sm.params.dir}")
cases, month, treat, delay, qc = [], [], [], [], []
with tempfile.TemporaryDirectory(dir=sm.params.tmp) as tmp:
    for f in files:
        dbf = os.path.join(tmp, "x.dbf")
        dbc2dbf(f, dbf)
        df = pd.DataFrame(iter(DBF(dbf, encoding="latin-1")))[COLS].astype(str)
        os.remove(dbf)
        df = df.apply(lambda s: s.str.strip())
        df["year"] = df["ANO_DIAGN"].astype(int)
        df["month"] = df["ANOMES_DIA"].str[4:6].astype(int)
        df["category"] = df["DIAGNOSTIC"].map(CAT)
        df["age"] = pd.to_numeric(df["IDADE"], errors="coerce").where(lambda a: a < 999)
        df["sex"] = df["SEXO"].map({"F": "female", "M": "male"})
        df["region"] = df["UF_RESID"].map(ufs)
        if df["region"].isna().any():
            raise ValueError(f"{f}: states not in the state table {set(df.loc[df['region'].isna(), 'UF_RESID'])}")
        if df["category"].isna().any():
            raise ValueError(f"{f}: unknown DIAGNOSTIC codes {set(df.loc[df['category'].isna(), 'DIAGNOSTIC'])}")
        q = df.groupby(["year", "category"]).agg(records=("sex", "size"),
                                                 unknown_age=("age", lambda a: int(a.isna().sum())),
                                                 unknown_sex=("sex", lambda s: int(s.isna().sum())),
                                                 no_treatment=("TRATAMENTO", lambda t: int((t == "5").sum())))
        qc.append(q.reset_index().assign(file=os.path.basename(f)))
        month.append(df.groupby(["year", "month", "region", "category"]).size().rename("cases").reset_index())
        ok = df[df["age"].notna() & df["sex"].notna() & df["DIAG_DETH"].str.startswith("C")]
        ok = ok.assign(age_start=np.minimum(ok["age"] // 5 * 5, 80).astype(int))
        cases.append(ok.groupby(["year", "region", "sex", "age_start", "DIAG_DETH", "category"]).size()
                     .rename("cases").reset_index())
        mal = df[df["category"] == "malignant"]
        mal = mal.assign(treatment=mal["TRATAMENTO"].map(TREAT), stage=mal["ESTADIAM"].map(STAGE).fillna("unknown"),
                         days=days_class(mal["TEMPO_TRAT"]))
        treat.append(mal.groupby(["year", "region", "DIAG_DETH", "treatment", "stage"]).size()
                     .rename("cases").reset_index())
        delay.append(mal.groupby(["year", "region", "DIAG_DETH", "days"]).size().rename("cases").reset_index())
        print(f"{os.path.basename(f)}: {len(df):,} records", file=sys.stderr)

ren = {"DIAG_DETH": "code"}
pd.concat(cases).rename(columns=ren).to_csv(sm.output.cases, sep="\t", index=False)
pd.concat(month).rename(columns=ren).to_csv(sm.output.month, sep="\t", index=False)
pd.concat(treat).rename(columns=ren).to_csv(sm.output.treatment, sep="\t", index=False)
pd.concat(delay).rename(columns=ren).to_csv(sm.output.delay, sep="\t", index=False)
pd.concat(qc).to_csv(sm.output.qc, sep="\t", index=False)
