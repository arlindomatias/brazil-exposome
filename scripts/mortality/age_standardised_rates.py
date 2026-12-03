"""Age-standardised cancer death rates (direct method) per year x area x sex x cancer site.

Snakemake script. Deaths: SIM SQLite database (age from IDADE, sex from SEXO, state from CODMUNRES).
Population: data/population_uf_sex_age.tsv (single ages, 80 = 80+). Standard: config `asr.standard`
(5-year groups up to 80+). Areas: Brazil and its five regions; sexes: all, male, female; sites: config
`asr.sites` (label -> list of 3-character ICD-10 codes, or "ALL" for C00-C97).

IDADE: first digit is the unit (0-3 = minutes/hours/days/months -> age 0; 4 = years; 5 = 100 + value
years); 999 or blank = unknown. SEXO: 1 male, 2 female; other codes unknown. Deaths with unknown age are
left out of every rate; deaths with unknown sex count only in sex = "all". Both are written to
results/asr_excluded.tsv.

ASR = sum_i w_i * d_i / p_i * 100,000 (w_i = standard weights summing to 1); variance
sum_i w_i^2 * d_i / p_i^2 (Poisson deaths); 95% CI = ASR +/- 1.96 SE, floored at 0.
"""
import sqlite3
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")

cfg = sm.config
first, last = cfg["population"]["first_year"], cfg["population"]["last_year"]
ufs = pd.read_csv(sm.input.ufs, sep="\t", dtype=str)
std = pd.read_csv(sm.input.standard, sep="\t")
std["w"] = std["weight"] / std["weight"].sum()
sites_cfg = cfg["asr"]["sites"]

con = sqlite3.connect(f"file:{sm.input.db}?mode=ro", uri=True)
d = pd.read_sql_query(
    f"""SELECT CAST(ANO AS INTEGER) AS year, substr(CODMUNRES, 1, 2) AS uf,
               CASE SEXO WHEN '1' THEN 'male' WHEN '2' THEN 'female' ELSE 'unknown' END AS sex,
               CASE WHEN substr(IDADE, 1, 1) IN ('0', '1', '2', '3') AND IDADE <> '' THEN 0
                    WHEN substr(IDADE, 1, 1) = '4' THEN CAST(substr(IDADE, 2, 2) AS INTEGER)
                    WHEN substr(IDADE, 1, 1) = '5' THEN 100 + CAST(substr(IDADE, 2, 2) AS INTEGER)
                    ELSE NULL END AS age,
               substr(CAUSABAS, 1, 3) AS code, COUNT(*) AS deaths
        FROM {cfg['input']['table']}
        WHERE CAST(ANO AS INTEGER) BETWEEN ? AND ?
        GROUP BY year, uf, sex, age, code""",
    con, params=(first, last))
con.close()

# Record and drop what cannot enter the rates
excluded = pd.concat([
    d[d["age"].isna()].groupby("year", as_index=False)["deaths"].sum().assign(reason="unknown age"),
    d[d["age"].notna() & (d["sex"] == "unknown")].groupby("year", as_index=False)["deaths"].sum()
     .assign(reason="unknown sex (kept in sex = all)"),
], ignore_index=True)[["year", "reason", "deaths"]]
d = d[d["age"].notna()].copy()
d["age_start"] = np.minimum(d["age"].astype(int) // 5 * 5, 80)
d = d.merge(ufs[["uf", "region"]], on="uf", how="left")
if d["region"].isna().any():
    raise ValueError(f"Unknown state codes: {sorted(d.loc[d['region'].isna(), 'uf'].unique())}")

pop = pd.read_csv(sm.input.population, sep="\t", dtype={"uf": str}).merge(ufs[["uf", "region"]], on="uf")
pop["age_start"] = np.minimum(pop["age"] // 5 * 5, 80)


def expand(df, value):
    """Rows for Brazil + region, and for sex all + the sex itself."""
    parts = []
    for area_col in ("Brazil", "region"):
        a = df.assign(area="Brazil" if area_col == "Brazil" else df["region"])
        parts.append(a.assign(sex_out="all"))
        parts.append(a[a["sex"].isin(["male", "female"])].assign(sex_out=a["sex"]))
    out = pd.concat(parts, ignore_index=True)
    keys = ["year", "area", "sex_out", "age_start"] + (["code"] if "code" in df else [])
    return out.groupby(keys, as_index=False)[value].sum().rename(columns={"sex_out": "sex"})


deaths = expand(d, "deaths")
popg = expand(pop, "population")

rows = []
for label, codes in sites_cfg.items():
    sel = deaths if codes == "ALL" else deaths[deaths["code"].isin(codes)]
    dd = sel.groupby(["year", "area", "sex", "age_start"], as_index=False)["deaths"].sum()
    # Complete grid: every age group of every year x area x sex, zero deaths included
    g = popg.merge(dd, on=["year", "area", "sex", "age_start"], how="left").fillna({"deaths": 0})
    g = g.merge(std[["age_start", "w"]], on="age_start")
    g["rate"] = g["deaths"] / g["population"]
    g["wr"] = g["w"] * g["rate"]
    g["wv"] = g["w"] ** 2 * g["deaths"] / g["population"] ** 2
    s = g.groupby(["year", "area", "sex"], as_index=False).agg(
        deaths=("deaths", "sum"), population=("population", "sum"), asr=("wr", "sum"), var=("wv", "sum"))
    s["crude_rate"] = 1e5 * s["deaths"] / s["population"]
    s["asr"] = 1e5 * s["asr"]
    se = 1e5 * np.sqrt(s["var"])
    s["asr_lo"] = np.maximum(s["asr"] - 1.96 * se, 0)
    s["asr_hi"] = s["asr"] + 1.96 * se
    code_txt = "C00-C97" if codes == "ALL" else ",".join(codes)
    rows.append(s.drop(columns="var").assign(site=label, codes=code_txt))

out = pd.concat(rows, ignore_index=True)
out["deaths"] = out["deaths"].astype(int)
out = out[["site", "codes", "area", "sex", "year", "deaths", "population", "crude_rate", "asr", "asr_lo", "asr_hi"]]
out.to_csv(sm.output.asr, sep="\t", index=False, float_format="%.4f")
excluded.to_csv(sm.output.excluded, sep="\t", index=False)
print(f"{len(out):,} rows: {out['site'].nunique()} sites x {out['area'].nunique()} areas x "
      f"{out['sex'].nunique()} sexes x {out['year'].nunique()} years; excluded {excluded.groupby('reason')['deaths'].sum().to_dict()}",
      file=sys.stderr)
