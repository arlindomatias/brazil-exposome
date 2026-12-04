"""Monthly cancer death counts from the SIM SQLite database.

Snakemake script. Month = characters 3-4 of DTOBITO (DDMMYYYY); year = ANO (the source file year, equal
to the year in DTOBITO for every complete date). Records whose DTOBITO is not 8 characters (year only or
month + year, 1996-2000) have no usable month and are left out; their number is written to the log and
to results/deaths_by_month_excluded.tsv.
Writes results/deaths_by_month.tsv (year, month, deaths). Seasonality is estimated from this series by
STL (stl_decomposition.py).
"""
import sqlite3
import sys

import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")

cfg = sm.config
table = cfg["input"]["table"]
first, last = cfg["period"]["first_year"], cfg["period"]["last_year"]

con = sqlite3.connect(f"file:{sm.input.db}?mode=ro", uri=True)
counts = pd.read_sql_query(
    f"""SELECT CAST(ANO AS INTEGER) AS year, CAST(substr(DTOBITO, 3, 2) AS INTEGER) AS month,
               COUNT(*) AS deaths
        FROM {table}
        WHERE length(DTOBITO) = 8 AND CAST(ANO AS INTEGER) BETWEEN ? AND ?
        GROUP BY year, month""",
    con, params=(first, last))
excluded = pd.read_sql_query(
    f"""SELECT CAST(ANO AS INTEGER) AS year, COUNT(*) AS records_without_month
        FROM {table}
        WHERE length(COALESCE(DTOBITO, '')) <> 8 AND CAST(ANO AS INTEGER) BETWEEN ? AND ?
        GROUP BY year""",
    con, params=(first, last))
con.close()

if not counts["month"].between(1, 12).all():
    raise ValueError(f"Invalid months: {sorted(counts.loc[~counts['month'].between(1, 12), 'month'].unique())}")
grid = pd.MultiIndex.from_product([range(first, last + 1), range(1, 13)], names=["year", "month"])
monthly = counts.set_index(["year", "month"])["deaths"].reindex(grid, fill_value=0).reset_index()
if (monthly["deaths"] == 0).any():
    raise ValueError("Some months have no deaths: check the database")

monthly.to_csv(sm.output.monthly, sep="\t", index=False)
excluded.to_csv(sm.output.excluded, sep="\t", index=False)
print(f"{len(monthly)} months, {monthly['deaths'].sum():,} deaths; "
      f"{excluded['records_without_month'].sum()} records without a month left out", file=sys.stderr)
