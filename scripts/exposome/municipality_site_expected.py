"""Observed and expected cancer deaths per municipality and cancer site (Snakemake script).

Years: config `exwas.years` (first, last), pooled. Sites: config `asr.sites` ("ALL" = every C code); sites of
`asr.sex_only` count only deaths and population of that sex. Municipality of residence = first 6 digits of
CODMUNRES (SQLite) and of COD_MUN (POPSVS zips, one per year, summed over the years).

Expected deaths = indirect standardisation: national death rates by sex x 5-year age group (80+ open) of the
site over the period, times the municipality's population in each sex x age group. observed / expected is the
standardised mortality ratio (SMR).

Deaths with unknown age or sex, or whose municipality is not in the population files (codes UF0000), are left
out of both the observed counts and the national rates, and counted.

Outputs: data/municipality_site_observed_expected.tsv (site, mun, observed, expected, population) and
results/exwas_excluded.tsv (site, reason, deaths).
"""
import sqlite3
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.params.popdir)
from popsvs import read_popsvs_zip  # noqa: E402

cfg = sm.config
first, last = [int(y) for y in cfg["exwas"]["years"]]
sites = cfg["asr"]["sites"]
sex_only = cfg["asr"].get("sex_only", {})

# population: municipality x sex x 5-year age group, summed over the years
pops = []
for zpath in sm.input.zips:
    p = read_popsvs_zip(zpath)
    pops.append(pd.DataFrame({"mun": p["COD_MUN"].str[:6],
                              "sex": p["SEXO"].map({"1": "male", "2": "female"}),
                              "age_start": np.minimum(p["IDADE"].astype(int) // 5 * 5, 80),
                              "population": p["POP"].astype(np.int64)})
                .groupby(["mun", "sex", "age_start"], as_index=False)["population"].sum())
    print(f"{zpath}: {pops[-1]['population'].sum():,}", file=sys.stderr)
pop = pd.concat(pops).groupby(["mun", "sex", "age_start"], as_index=False)["population"].sum()
if pop["sex"].isna().any():
    raise ValueError("unexpected SEXO codes in POPSVS")

con = sqlite3.connect(f"file:{sm.input.db}?mode=ro", uri=True)
d = pd.read_sql_query(
    f"""SELECT substr(CODMUNRES, 1, 6) AS mun,
               CASE SEXO WHEN '1' THEN 'male' WHEN '2' THEN 'female' ELSE NULL END AS sex,
               CASE WHEN substr(IDADE, 1, 1) IN ('0', '1', '2', '3') AND IDADE <> '' THEN 0
                    WHEN substr(IDADE, 1, 1) = '4' THEN CAST(substr(IDADE, 2, 2) AS INTEGER)
                    WHEN substr(IDADE, 1, 1) = '5' THEN 100 + CAST(substr(IDADE, 2, 2) AS INTEGER)
                    ELSE NULL END AS age,
               substr(CAUSABAS, 1, 3) AS code, COUNT(*) AS deaths
        FROM {cfg['input']['table']}
        WHERE CAST(ANO AS INTEGER) BETWEEN {first} AND {last}
        GROUP BY mun, sex, age, code""", con)
con.close()

rows, excluded = [], []
for label, codes in sites.items():
    s = d if codes == "ALL" else d[d["code"].isin(codes)]
    if label in sex_only:
        s = s[s["sex"] == sex_only[label]]
        ps = pop[pop["sex"] == sex_only[label]]
    else:
        ps = pop
    n_unknown = int(s.loc[s["sex"].isna() | s["age"].isna(), "deaths"].sum())
    s = s[s["sex"].notna() & s["age"].notna()].copy()
    known = s["mun"].isin(ps["mun"])
    n_mun = int(s.loc[~known, "deaths"].sum())
    s = s[known]
    excluded += [dict(site=label, reason="unknown age or sex", deaths=n_unknown),
                 dict(site=label, reason="municipality not in the population files", deaths=n_mun)]
    s["age_start"] = np.minimum(s["age"].astype(int) // 5 * 5, 80)
    g = (ps.merge(s.groupby(["mun", "sex", "age_start"], as_index=False)["deaths"].sum(),
                  on=["mun", "sex", "age_start"], how="left").fillna({"deaths": 0}))
    nat = g.groupby(["sex", "age_start"])[["deaths", "population"]].sum()
    rate = (nat["deaths"] / nat["population"]).rename("rate").reset_index()
    g = g.merge(rate, on=["sex", "age_start"])
    g["expected"] = g["rate"] * g["population"]
    m = g.groupby("mun", as_index=False).agg(observed=("deaths", "sum"), expected=("expected", "sum"),
                                             population=("population", "sum"))
    if not np.isclose(m["observed"].sum(), m["expected"].sum()):
        raise ValueError(f"{label}: observed and expected totals differ")
    m.insert(0, "site", label)
    rows.append(m)
    print(f"{label}: {int(m['observed'].sum()):,} deaths, {len(m)} municipalities, "
          f"{int((m['observed'] == 0).sum())} with none; excluded {n_unknown} unknown age/sex, {n_mun} unknown "
          "municipality", file=sys.stderr)

out = pd.concat(rows)
out["population"] = out["population"] / (last - first + 1)   # mean yearly population
out.to_csv(sm.output.table, sep="\t", index=False, float_format="%.4f")
pd.DataFrame(excluded).to_csv(sm.output.excluded, sep="\t", index=False)
