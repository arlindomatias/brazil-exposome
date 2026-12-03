"""Cancer deaths by region and year: share of all deaths and rate per 100,000 inhabitants.

Snakemake script. Cancer deaths come from the SIM SQLite database (state = first 2 digits of CODMUNRES);
deaths of all causes from the aggregated table built outside Snakemake from the raw SIM files (it also
carries its own cancer count, which must match the database for every year x state); population from
data/population_uf_sex_age.tsv (2000 on). Writes results/cancer_by_region_year.tsv with one row per
year x area (Brazil and the five regions): deaths_cancer, deaths_all, pct_of_deaths, population,
rate_per_100k (empty before the first population year).
"""
import sqlite3
import sys

import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")

cfg = sm.config
first, last = cfg["period"]["first_year"], cfg["period"]["last_year"]
ufs = pd.read_csv(sm.input.ufs, sep="\t", dtype=str)

con = sqlite3.connect(f"file:{sm.input.db}?mode=ro", uri=True)
cancer = pd.read_sql_query(
    f"""SELECT CAST(ANO AS INTEGER) AS year, substr(CODMUNRES, 1, 2) AS uf, COUNT(*) AS deaths_cancer
        FROM {cfg['input']['table']}
        WHERE CAST(ANO AS INTEGER) BETWEEN ? AND ?
        GROUP BY year, uf""",
    con, params=(first, last))
con.close()

allc = pd.read_csv(sm.input.all_causes, sep="\t", dtype={"uf": str, "month": str})
allc = allc[allc["year"].between(first, last)].groupby(["year", "uf"], as_index=False)[
    ["deaths_all", "deaths_cancer"]].sum()

# The two sources must agree on cancer deaths for every year x state
check = cancer.merge(allc, on=["year", "uf"], how="outer", suffixes=("_db", "_raw")).fillna(0)
bad = check[check["deaths_cancer_db"] != check["deaths_cancer_raw"]]
if not bad.empty:
    raise ValueError(f"Cancer counts differ between the database and the all-causes table:\n{bad}")
unknown = set(allc["uf"]) - set(ufs["uf"])
if unknown:
    raise ValueError(f"States not in {sm.input.ufs}: {sorted(unknown)}")

deaths = cancer.merge(allc[["year", "uf", "deaths_all"]], on=["year", "uf"]).merge(ufs[["uf", "region"]], on="uf")
pop = pd.read_csv(sm.input.population, sep="\t", dtype={"uf": str}).groupby(["year", "uf"], as_index=False)[
    "population"].sum().merge(ufs[["uf", "region"]], on="uf")

region = deaths.groupby(["year", "region"], as_index=False)[["deaths_cancer", "deaths_all"]].sum()
region_pop = pop.groupby(["year", "region"], as_index=False)["population"].sum()
brazil = deaths.groupby("year", as_index=False)[["deaths_cancer", "deaths_all"]].sum().assign(region="Brazil")
brazil_pop = pop.groupby("year", as_index=False)["population"].sum().assign(region="Brazil")

out = (pd.concat([brazil, region], ignore_index=True)
       .merge(pd.concat([brazil_pop, region_pop], ignore_index=True), on=["year", "region"], how="left")
       .rename(columns={"region": "area"}))
out["pct_of_deaths"] = 100 * out["deaths_cancer"] / out["deaths_all"]
out["rate_per_100k"] = 1e5 * out["deaths_cancer"] / out["population"]
out["population"] = out["population"].astype("Int64")
order = ["Brazil", "North", "Northeast", "Southeast", "South", "Center-West"]
out["area"] = pd.Categorical(out["area"], order, ordered=True)
out = out.sort_values(["area", "year"])[
    ["year", "area", "deaths_cancer", "deaths_all", "pct_of_deaths", "population", "rate_per_100k"]]
out.to_csv(sm.output[0], sep="\t", index=False, float_format="%.4f")
print(f"{out['year'].nunique()} years x {out['area'].nunique()} areas; cancer counts match in "
      f"{len(check)} year x state cells", file=sys.stderr)
