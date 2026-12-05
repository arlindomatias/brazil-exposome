"""Observed and expected cancer deaths per municipality, site and period, for the change design (Snakemake script).

Periods: config `change.periods` (two [first, last] pairs). Sites: config `asr.sites` ("ALL" = every C code); sites
of `asr.sex_only` count only deaths and population of that sex. Municipality of residence = first 6 digits of
CODMUNRES (SQLite) and of COD_MUN (POPSVS zips, summed over the years of each period).

Expected deaths = indirect standardisation with the national sex x 5-year age (80+ open) rates of the SAME period,
so the SMR of each period is relative to the national level of that period. Same rules as
municipality_site_expected.py (deaths with unknown age or sex, or a municipality not in the population files, are
left out and counted).

Also per municipality and period, from all cancer deaths: the death-certificate indicators (as
certificate_indicators.py: % in hospital, LOCOCOR 1; % unspecified site, C76-C80), and the population of the
census years `change.exposure_years` (for population density).

Outputs: data/change_observed_expected.tsv (site, period, mun, observed, expected),
data/change_municipality_period.tsv (period, mun, deaths, hospital_deaths, unspecified_site),
data/change_census_population.tsv (year, mun, population), results/exwas_change_excluded.tsv
(site, period, reason, deaths).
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
periods = [tuple(int(y) for y in p) for p in cfg["change"]["periods"]]
census_years = [int(y) for y in cfg["change"]["exposure_years"]]
sites = cfg["asr"]["sites"]
sex_only = cfg["asr"].get("sex_only", {})
table = cfg["input"]["table"]
zips = dict(zip(sm.params.zip_years, sm.input.zips))


def period_label(p):
    return f"{p[0]}-{p[1]}"


def population(year):
    p = read_popsvs_zip(zips[year])
    out = pd.DataFrame({"mun": p["COD_MUN"].str[:6],
                        "sex": p["SEXO"].map({"1": "male", "2": "female"}),
                        "age_start": np.minimum(p["IDADE"].astype(int) // 5 * 5, 80),
                        "population": p["POP"].astype(np.int64)})
    if out["sex"].isna().any():
        raise ValueError(f"unexpected SEXO codes in POPSVS {year}")
    return out.groupby(["mun", "sex", "age_start"], as_index=False)["population"].sum()


census = []
for y in census_years:
    p = population(y).groupby("mun", as_index=False)["population"].sum()
    p.insert(0, "year", y)
    census.append(p)
pd.concat(census).to_csv(sm.output.census, sep="\t", index=False)

con = sqlite3.connect(f"file:{sm.input.db}?mode=ro", uri=True)
oe_rows, cert_rows, excluded = [], [], []
for per in periods:
    pl = period_label(per)
    pop = pd.concat([population(y) for y in range(per[0], per[1] + 1)])
    pop = pop.groupby(["mun", "sex", "age_start"], as_index=False)["population"].sum()
    print(f"{pl}: population {pop['population'].sum():,} person-years", file=sys.stderr)
    d = pd.read_sql_query(
        f"""SELECT substr(CODMUNRES, 1, 6) AS mun,
                   CASE SEXO WHEN '1' THEN 'male' WHEN '2' THEN 'female' ELSE NULL END AS sex,
                   CASE WHEN substr(IDADE, 1, 1) IN ('0', '1', '2', '3') AND IDADE <> '' THEN 0
                        WHEN substr(IDADE, 1, 1) = '4' THEN CAST(substr(IDADE, 2, 2) AS INTEGER)
                        WHEN substr(IDADE, 1, 1) = '5' THEN 100 + CAST(substr(IDADE, 2, 2) AS INTEGER)
                        ELSE NULL END AS age,
                   substr(CAUSABAS, 1, 3) AS code, COUNT(*) AS deaths
            FROM {table}
            WHERE CAST(ANO AS INTEGER) BETWEEN {per[0]} AND {per[1]}
            GROUP BY mun, sex, age, code""", con)
    c = pd.read_sql_query(
        f"""SELECT substr(CODMUNRES, 1, 6) AS mun, COUNT(*) AS deaths, SUM(LOCOCOR = '1') AS hospital,
                   SUM(substr(CAUSABAS, 1, 3) BETWEEN 'C76' AND 'C80') AS unspecified
            FROM {table}
            WHERE CAST(ANO AS INTEGER) BETWEEN {per[0]} AND {per[1]}
            GROUP BY mun""", con)
    c = c[c["mun"].isin(pop["mun"])]
    c["hospital_deaths"] = 100 * c["hospital"] / c["deaths"]
    c["unspecified_site"] = 100 * c["unspecified"] / c["deaths"]
    c.insert(0, "period", pl)
    cert_rows.append(c[["period", "mun", "deaths", "hospital_deaths", "unspecified_site"]])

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
        excluded += [dict(site=label, period=pl, reason="unknown age or sex", deaths=n_unknown),
                     dict(site=label, period=pl, reason="municipality not in the population files", deaths=n_mun)]
        s["age_start"] = np.minimum(s["age"].astype(int) // 5 * 5, 80)
        g = (ps.merge(s.groupby(["mun", "sex", "age_start"], as_index=False)["deaths"].sum(),
                      on=["mun", "sex", "age_start"], how="left").fillna({"deaths": 0}))
        nat = g.groupby(["sex", "age_start"])[["deaths", "population"]].sum()
        g = g.merge((nat["deaths"] / nat["population"]).rename("rate").reset_index(), on=["sex", "age_start"])
        g["expected"] = g["rate"] * g["population"]
        m = g.groupby("mun", as_index=False).agg(observed=("deaths", "sum"), expected=("expected", "sum"))
        if not np.isclose(m["observed"].sum(), m["expected"].sum()):
            raise ValueError(f"{label} {pl}: observed and expected totals differ")
        m.insert(0, "period", pl)
        m.insert(0, "site", label)
        oe_rows.append(m)
        print(f"  {label}: {int(m['observed'].sum()):,} deaths; excluded {n_unknown} unknown age/sex, "
              f"{n_mun} unknown municipality", file=sys.stderr)
con.close()

pd.concat(oe_rows).to_csv(sm.output.table, sep="\t", index=False, float_format="%.4f")
pd.concat(cert_rows).to_csv(sm.output.certificate, sep="\t", index=False, float_format="%.3f")
pd.DataFrame(excluded).to_csv(sm.output.excluded, sep="\t", index=False)
