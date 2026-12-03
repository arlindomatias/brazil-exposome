"""Cancer deaths by age (Snakemake script).

From the SQLite database: deaths per year x sex x age x 3-character ICD-10 site. Age from IDADE (first
digit = unit: 0-3 = minutes/hours/days/months -> age 0; 4 = years; 5 = 100 + value; 9 or blank = unknown).
SEXO 1 = male, 2 = female; other codes = unknown.

Writes:
- data/deaths_year_sex_age_site.tsv: year, sex, age_start (5-year groups, 90 = 90+), code, deaths
  (known age and sex only);
- results/age_at_death.tsv: per series (config `asr.sites`; sexes as in the joinpoint analysis) and year:
  number of deaths, mean, median and quartiles of the age at death (single years);
- results/deaths_by_age_excluded.tsv: deaths per year with unknown age or unknown sex.
"""
import sqlite3
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config

con = sqlite3.connect(f"file:{sm.input.db}?mode=ro", uri=True)
d = pd.read_sql_query(
    f"""SELECT CAST(ANO AS INTEGER) AS year,
               CASE SEXO WHEN '1' THEN 'male' WHEN '2' THEN 'female' ELSE 'unknown' END AS sex,
               CASE WHEN substr(IDADE, 1, 1) IN ('0', '1', '2', '3') AND IDADE <> '' THEN 0
                    WHEN substr(IDADE, 1, 1) = '4' THEN CAST(substr(IDADE, 2, 2) AS INTEGER)
                    WHEN substr(IDADE, 1, 1) = '5' THEN 100 + CAST(substr(IDADE, 2, 2) AS INTEGER)
                    ELSE NULL END AS age,
               substr(CAUSABAS, 1, 3) AS code, COUNT(*) AS deaths
        FROM {cfg['input']['table']} GROUP BY year, sex, age, code""", con)
con.close()

excluded = pd.concat([
    d[d["age"].isna()].groupby("year", as_index=False)["deaths"].sum().assign(reason="unknown age"),
    d[d["age"].notna() & (d["sex"] == "unknown")].groupby("year", as_index=False)["deaths"].sum()
     .assign(reason="unknown sex"),
], ignore_index=True)[["year", "reason", "deaths"]]
d = d[d["age"].notna() & (d["sex"] != "unknown")].copy()
d["age"] = d["age"].astype(int)

# 5-year groups up to 90+
d5 = d.assign(age_start=np.minimum(d["age"] // 5 * 5, 90))
d5 = d5.groupby(["year", "sex", "age_start", "code"], as_index=False)["deaths"].sum()
d5.to_csv(sm.output.table, sep="\t", index=False)


def wquantile(ages, w, q):
    c = np.cumsum(w) / w.sum()
    return float(ages[np.searchsorted(c, q)])


sex_only = cfg["asr"].get("sex_only", {})
rows = []
for label, codes in cfg["asr"]["sites"].items():
    sel = d if codes == "ALL" else d[d["code"].isin(codes)]
    sexes = [sex_only[label]] if label in sex_only else ["all", "male", "female"]
    for sex in sexes:
        s = sel if sex == "all" else sel[sel["sex"] == sex]
        for year, g in s.groupby("year"):
            a = g.groupby("age")["deaths"].sum().sort_index()
            ages, w = a.index.to_numpy(), a.to_numpy(float)
            rows.append(dict(site=label, sex=sex, year=year, deaths=int(w.sum()),
                             mean_age=float((ages * w).sum() / w.sum()), median_age=wquantile(ages, w, 0.5),
                             q25_age=wquantile(ages, w, 0.25), q75_age=wquantile(ages, w, 0.75)))
pd.DataFrame(rows).to_csv(sm.output.age_at_death, sep="\t", index=False, float_format="%.2f")
excluded.to_csv(sm.output.excluded, sep="\t", index=False)
print(f"{len(d5):,} rows; excluded {excluded.groupby('reason')['deaths'].sum().to_dict()}", file=sys.stderr)
