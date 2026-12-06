"""SUS hospital admissions of one year by municipality of residence, sex, age group and main diagnosis (Snakemake
script).

Input: the 27 x 12 reduced AIH files RD<UF><yy><mm>.dbc of the competence year, read with the shared dBase reader
(scripts/development/dbc_reader.py) restricted to the columns below; personal fields (birth date, CEP, AIH number,
CPF) are never read. Coding (SIH/SUS dictionary; checked on 2008, 2016 and 2024 files):
- only AIH type 1 (IDENT 1, normal admission); type 5 (long-stay continuation) is left out, as TabNet "Internações"
  (my choice);
- year = competence (processing) year of the file, ANO_CMPT, as TabNet's default (an admission of late December is
  usually processed in January);
- mun = MUNIC_RES (6 digits); codes outside the mesh are kept (reported later);
- sex: SEXO 1 male, 2 or 3 female (SIH codes female as 3), anything else -> 0 (unknown);
- age: COD_IDADE 4 = IDADE in years, 5 = 100 + IDADE, 0-3 (days, months) -> 0 years; other -> unknown (empty age
  group). Grouped by config `population.age_groups` (5-year, 80+ open: same groups as the POPSVS population);
- diagnosis = first 3 characters of DIAG_PRINC (ICD-10 category);
- in-hospital death MORTE 1; length of stay DIAS_PERM (days); ICU = UTI_MES_TO > 0 (days in ICU); cost VAL_TOT (BRL,
  nominal).
Output (data/sih_admissions/<year>.tsv.gz, kept per year: the merged table would not fit in memory): year, mun, sex,
age_group, diagnosis, admissions, deaths, days, icu, cost.
"""
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.params.dbc_dir)
from dbc_reader import read_dbc  # noqa: E402

groups = sm.config["population"]["age_groups"]
width, top = int(groups["width"]), int(groups["top"])
year = int(sm.wildcards.year)
COLUMNS = ["IDENT", "ANO_CMPT", "MUNIC_RES", "SEXO", "COD_IDADE", "IDADE", "DIAG_PRINC", "MORTE", "DIAS_PERM",
           "UTI_MES_TO", "VAL_TOT"]
KEYS = ["mun", "sex", "age_group", "diagnosis"]
parts, n_read, n_kept, n_type5 = [], 0, 0, 0
for path in sm.input.files:
    d = read_dbc(path, COLUMNS)
    n_read += len(d)
    if not (d["ANO_CMPT"] == str(year)).all():
        raise ValueError(f"{path}: competence year {d['ANO_CMPT'].unique()[:5]} differs from {year}")
    n_type5 += (d["IDENT"] == "5").sum()
    d = d[d["IDENT"] == "1"]
    n_kept += len(d)
    unit, value = d["COD_IDADE"], pd.to_numeric(d["IDADE"], errors="coerce")
    age = pd.Series(np.nan, index=d.index)
    age[unit.isin(["0", "1", "2", "3"])] = 0
    age[unit == "4"] = value
    age[unit == "5"] = 100 + value
    sex = np.select([d["SEXO"] == "1", d["SEXO"].isin(["2", "3"])], [1, 2], 0)
    t = pd.DataFrame({
        "mun": d["MUNIC_RES"].str[:6], "sex": sex,
        "age_group": (np.minimum(age // width * width, top)).astype("Int64"),
        "diagnosis": d["DIAG_PRINC"].str[:3].str.upper(), "admissions": 1,
        "deaths": (d["MORTE"] == "1").astype(int),
        "days": pd.to_numeric(d["DIAS_PERM"], errors="coerce").fillna(0).astype(int),
        "icu": (pd.to_numeric(d["UTI_MES_TO"], errors="coerce").fillna(0) > 0).astype(int),
        "cost": pd.to_numeric(d["VAL_TOT"], errors="coerce").fillna(0.0)})
    parts.append(t.groupby(KEYS, dropna=False).sum().reset_index())
out = pd.concat(parts).groupby(KEYS, dropna=False).sum().reset_index()
out.insert(0, "year", year)
if out["admissions"].sum() != n_kept:
    raise ValueError(f"{year}: aggregated admissions differ from records")
bad = ~out["diagnosis"].str.fullmatch(r"[A-Z]\d\d")
out.to_csv(sm.output[0], sep="\t", index=False, float_format="%.2f",
           compression={"method": "gzip", "compresslevel": 6, "mtime": 0})
print(f"{year}: {n_read:,} AIH read, {n_type5:,} long-stay (type 5) left out, {n_kept:,} admissions in {len(out):,} "
      f"cells; in-hospital deaths {out['deaths'].sum():,}; unknown sex {out.loc[out['sex'] == 0, 'admissions'].sum():,}"
      f", unknown age {out.loc[out['age_group'].isna(), 'admissions'].sum():,}; diagnosis not an ICD-10 category "
      f"{out.loc[bad, 'admissions'].sum():,} (e.g. {out.loc[bad, 'diagnosis'].unique()[:5].tolist()})",
      file=sys.stderr)
