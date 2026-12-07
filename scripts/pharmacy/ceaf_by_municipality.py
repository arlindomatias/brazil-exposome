"""CEAF drug authorisations (SIA APAC-medication files) of one processing year by municipality (Snakemake script).

User request 2026-12-06 ("busque os novos dados"): drug dispensing of the Specialised Component of Pharmaceutical
Assistance (CEAF) as an indicator of diagnosed and treated disease that does not depend on the death certificate
(anti-dementia drugs for Alzheimer disease, anti-parkinsonian drugs, multiple-sclerosis drugs, riluzole, ...).
Input: the AM<UF><yy><mm>.dbc files of one year listed in the download manifest ($DATA, see rule download_sia_am).
Columns read: AP_CMP (competence = month of the dispensing), AP_PRIPAL (drug procedure, SIGTAP), AP_CIDPRI (ICD-10),
AP_MUNPCN (municipality of residence), AP_SEXO, AP_COIDADE / AP_NUIDADE (age), AP_TPAPAC (1 initial authorisation =
start of a treatment, 2 continuation, 3 single), AP_VL_AP (amount, BRL). The personal fields (CNS, postcode,
authorisation number) are never read.

Each record is one patient's authorisation of one drug in one competence month ("patient-drug-months"). Records whose
3-character ICD-10 is a code of config `outcomes.definitions` keep their drug and ICD; every other record is summed
into icd "*", drug "*" (all CEAF use, an access denominator). A file holds the records processed in its month,
including late competences: the output keeps the competence, and rule ceaf_dispensing sums over all files.
Age: AP_COIDADE 4 = years, 5 = 100 + years, 0-3 = under 1; groups of config `population.age_groups`; sex M / F
-> 1 / 2, else 0.
Output (temporary) data/ceaf_dispensing/<year>.tsv.gz: cmp_year, cmp_month, mun, sex, age_group, icd, drug, tpapac,
records, amount.
"""
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, f"{sm.scriptdir}/../development")
from dbc_reader import read_dbc  # noqa: E402

groups = sm.config["population"]["age_groups"]
width, top = int(groups["width"]), int(groups["top"])
codes = {c for o in sm.config["outcomes"]["definitions"].values() for c in o.get("codes", [])}
COLS = ["AP_CMP", "AP_PRIPAL", "AP_CIDPRI", "AP_MUNPCN", "AP_SEXO", "AP_COIDADE", "AP_NUIDADE", "AP_TPAPAC",
        "AP_VL_AP"]
KEYS = ["cmp_year", "cmp_month", "mun", "sex", "age_group", "icd", "drug", "tpapac"]
man = pd.read_csv(sm.input.manifest, sep="\t")
files = man.loc[man["status"] != "missing", "path"].tolist()
parts, n_all, n_kept = [], 0, 0
for path in files:
    d = read_dbc(path, COLS)
    n_all += len(d)
    val = pd.to_numeric(d["AP_NUIDADE"], errors="coerce")
    age = pd.Series(np.nan, index=d.index)
    age[d["AP_COIDADE"] == "4"] = val
    age[d["AP_COIDADE"] == "5"] = 100 + val
    age[d["AP_COIDADE"].isin(["0", "1", "2", "3"])] = 0
    icd = d["AP_CIDPRI"].str[:3]
    keep = icd.isin(codes)
    n_kept += int(keep.sum())
    t = pd.DataFrame({
        "cmp_year": pd.to_numeric(d["AP_CMP"].str[:4], errors="coerce").astype("Int64"),
        "cmp_month": pd.to_numeric(d["AP_CMP"].str[4:6], errors="coerce").astype("Int64"),
        "mun": d["AP_MUNPCN"].str[:6],
        "sex": d["AP_SEXO"].map({"M": 1, "F": 2, "1": 1, "2": 2}).fillna(0).astype(int),
        "age_group": (np.minimum(age // width * width, top)).astype("Int64"),
        "icd": icd.where(keep, "*"),
        "drug": d["AP_PRIPAL"].where(keep, "*"),
        "tpapac": d["AP_TPAPAC"].where(keep, "*"),
        "amount": pd.to_numeric(d["AP_VL_AP"], errors="coerce").fillna(0.0)})
    parts.append(t.groupby(KEYS, dropna=False).agg(records=("amount", "size"), amount=("amount", "sum")).reset_index())
out = pd.concat(parts).groupby(KEYS, dropna=False)[["records", "amount"]].sum().reset_index()
out.to_csv(sm.output[0], sep="\t", index=False, float_format="%.2f",
           compression={"method": "gzip", "compresslevel": 6, "mtime": 0})
print(f"{sm.wildcards.year}: {len(files)} files ({int((man['status'] == 'missing').sum())} state-months missing on the "
      f"FTP), {n_all:,} records, {n_kept:,} with an outcome ICD-10; competences "
      f"{out.groupby('cmp_year')['records'].sum().to_dict()}", file=sys.stderr)
