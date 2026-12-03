"""Yearly death counts from the SIM SQLite database: total and per cancer site.

Snakemake script. Cancer site = first 3 characters of the underlying cause (ICD-10 C00-C97).
Writes results/deaths_by_year.tsv (year, deaths) and results/deaths_by_year_site.tsv
(year, code, site, deaths; every year x code combination, zeros included).
"""
import sqlite3
import sys

import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")

cfg = sm.config
table = cfg["input"]["table"]
first, last = cfg["period"]["first_year"], cfg["period"]["last_year"]

# Read-only connection: the database is the fixed input of the analysis
con = sqlite3.connect(f"file:{sm.input.db}?mode=ro", uri=True)
counts = pd.read_sql_query(
    f"""SELECT CAST(ANO AS INTEGER) AS year, substr(CAUSABAS, 1, 3) AS code, COUNT(*) AS deaths
        FROM {table}
        WHERE CAST(ANO AS INTEGER) BETWEEN ? AND ?
        GROUP BY year, code""",
    con, params=(first, last))
con.close()

sites = pd.read_csv(sm.input.sites, sep="\t")
unknown = sorted(set(counts["code"]) - set(sites["code"]))
if unknown:
    raise ValueError(f"Codes missing from {sm.input.sites}: {unknown}")

# Complete grid so a site with no deaths in a year shows 0, not a gap
years = range(first, last + 1)
grid = pd.MultiIndex.from_product([years, sorted(counts["code"].unique())], names=["year", "code"])
by_site = (counts.set_index(["year", "code"])["deaths"].reindex(grid, fill_value=0)
           .reset_index().merge(sites, on="code", how="left")
           [["year", "code", "site", "deaths"]])

total = by_site.groupby("year", as_index=False)["deaths"].sum()
missing_years = sorted(set(years) - set(counts["year"]))
if missing_years:
    raise ValueError(f"No deaths for years {missing_years}: check the database")

total.to_csv(sm.output.total, sep="\t", index=False)
by_site.to_csv(sm.output.by_site, sep="\t", index=False)
print(f"{len(total)} years, {by_site['code'].nunique()} sites, {total['deaths'].sum():,} deaths", file=sys.stderr)
