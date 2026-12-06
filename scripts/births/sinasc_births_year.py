"""Live births of one SINASC year by municipality of residence and mother's age group (Snakemake script).

Input: the 27 state files DN<UF><year>.dbc (residence), read with the shared dBase reader
(scripts/development/dbc_reader.py) restricted to CODMUNRES, IDADEMAE, PESO, GESTACAO, APGAR5, IDANOMAL, CODANOMAL.
Coding (SINASC dictionary; checked on 2000, 2010 and 2024 files):
- mun = first 6 digits of CODMUNRES (7 digits in the early years); codes outside the mesh are kept (reported later);
- mother_age_group: IDADEMAE in years, 5-year groups from 10 (10-14) to 45 (45+ open); < 10, 99 or blank -> unknown
  (empty);
- birth weight PESO in grams: known when 300-7000 g (my choice: outside = implausible, treated as unknown); low < 2500,
  very low < 1500;
- gestational age GESTACAO (categories 1 < 22, 2 22-27, 3 28-31, 4 32-36, 5 37-41, 6 >= 42 weeks; 9 / blank unknown):
  preterm = 1-4. From 2011 the new birth certificate computes GESTACAO from SEMAGESTAC (weeks), which raised the
  recorded preterm share (series break, documented in the outcome notes);
- Apgar at 5 minutes APGAR5 0-10 known, low < 7;
- congenital anomaly: IDANOMAL 1 yes, 2 no (known), 9 / blank unknown; a birth with any ICD-10 Q code in CODANOMAL also
  counts as "yes". Every 3-character Q code of CODANOMAL (several codes concatenated) is counted once per birth.
Columns IDANOMAL, CODANOMAL and APGAR5 missing from a file (some early state files) are treated as unknown (logged).
Outputs (temporary per year, merged by rule sinasc_births):
- births: year, mun, mother_age_group, births, weight_known, low_weight, very_low_weight, gestation_known, preterm,
  apgar5_known, low_apgar5, anomaly_known, anomaly;
- anomalies: year, mun, mother_age_group, code (3-character Q code), births (births with that code).
"""
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.params.dbc_dir)
from dbc_reader import read_dbc  # noqa: E402

year = int(sm.wildcards.year)
COLUMNS = ["CODMUNRES", "IDADEMAE", "PESO", "GESTACAO", "APGAR5", "IDANOMAL", "CODANOMAL"]
OPTIONAL = ["IDANOMAL", "CODANOMAL", "APGAR5"]   # absent from some early files (e.g. DNRO2000 has no IDANOMAL)


def read_columns(path):
    """read_dbc with the optional columns that the file has; the absent ones are blank (unknown)."""
    present = list(COLUMNS)
    while True:
        try:
            d = read_dbc(path, present)
            break
        except ValueError as e:
            gone = [c for c in OPTIONAL if c in present and f"'{c}'" in str(e)]
            if not gone:
                raise
            present = [c for c in present if c not in gone]
    for c in set(COLUMNS) - set(present):
        d[c] = ""
        print(f"{path}: no column {c} (treated as unknown)", file=sys.stderr)
    return d


parts, anomalies, n_total = [], [], 0
for path in sm.input.files:
    d = read_columns(path)
    n_total += len(d)
    mun = d["CODMUNRES"].str[:6]
    age = pd.to_numeric(d["IDADEMAE"], errors="coerce")
    age = age.where(age.between(10, 98))
    age_group = (np.minimum(age // 5 * 5, 45)).astype("Int64")
    weight = pd.to_numeric(d["PESO"], errors="coerce")
    w_known = weight.between(300, 7000)
    gest = d["GESTACAO"]
    g_known = gest.isin(list("123456"))
    apgar = pd.to_numeric(d["APGAR5"], errors="coerce")
    a_known = apgar.between(0, 10)
    codes = d["CODANOMAL"].str.upper().str.findall(r"Q\d\d")
    has_q = codes.str.len() > 0
    an_yes = (d["IDANOMAL"] == "1") | has_q
    an_known = an_yes | (d["IDANOMAL"] == "2")
    t = pd.DataFrame({
        "mun": mun, "mother_age_group": age_group, "births": 1,
        "weight_known": w_known.astype(int), "low_weight": (w_known & (weight < 2500)).astype(int),
        "very_low_weight": (w_known & (weight < 1500)).astype(int),
        "gestation_known": g_known.astype(int), "preterm": gest.isin(list("1234")).astype(int),
        "apgar5_known": a_known.astype(int), "low_apgar5": (a_known & (apgar < 7)).astype(int),
        "anomaly_known": an_known.astype(int), "anomaly": an_yes.astype(int)})
    parts.append(t.groupby(["mun", "mother_age_group"], dropna=False).sum().reset_index())
    q = pd.DataFrame({"mun": mun[has_q], "mother_age_group": age_group[has_q],
                      "code": codes[has_q].map(lambda c: sorted(set(c)))}).explode("code")
    anomalies.append(q.groupby(["mun", "mother_age_group", "code"], dropna=False).size().rename("births")
                     .reset_index())
    print(f"{path}: {len(d):,} births; unknown weight {(~w_known).sum():,}, unknown gestation {(~g_known).sum():,}, "
          f"anomaly yes {an_yes.sum():,} (IDANOMAL 1 {(d['IDANOMAL'] == '1').sum():,}, Q code {has_q.sum():,})",
          file=sys.stderr)
b = pd.concat(parts).groupby(["mun", "mother_age_group"], dropna=False).sum().reset_index()
b.insert(0, "year", year)
if b["births"].sum() != n_total:
    raise ValueError(f"{year}: aggregated births differ from records")
a = pd.concat(anomalies).groupby(["mun", "mother_age_group", "code"], dropna=False)["births"].sum().reset_index()
a.insert(0, "year", year)
gz = {"method": "gzip", "compresslevel": 6, "mtime": 0}
b.to_csv(sm.output.births, sep="\t", index=False, compression=gz)
a.to_csv(sm.output.anomalies, sep="\t", index=False, compression=gz)
s = b.sum(numeric_only=True)
print(f"{year}: {n_total:,} births; low weight {100 * s.low_weight / s.weight_known:.1f}%, preterm "
      f"{100 * s.preterm / s.gestation_known:.1f}%, low Apgar5 {100 * s.low_apgar5 / s.apgar5_known:.1f}%, anomaly "
      f"{1000 * s.anomaly / s.births:.1f} per 1,000; unknown mother age "
      f"{b.loc[b['mother_age_group'].isna(), 'births'].sum():,}", file=sys.stderr)
