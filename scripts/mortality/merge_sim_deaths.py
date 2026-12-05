"""Merge the yearly SIM death tables into one analysis table (Snakemake script).

Inputs: data/sim_deaths/<year>.tsv.gz (scripts/mortality/sim_deaths_by_municipality.py). Codes outside the current
IBGE mesh (data/municipality_coordinates.tsv), including "unknown municipality" codes ending in 0000, are kept and
reported per year (deaths and share) so each analysis decides how to treat them.

Output data/deaths_municipality_sex_age_cause.tsv.gz: year, mun, sex (1 male, 2 female, 0 unknown), age_group (lower
bound of the 5-year group, top group open; empty = unknown age), cause (3-character ICD-10), deaths. Kept in the
repository (SSD) so analyses do not read $DATA.
"""
import sys

import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
muns = set(pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str})["mun"])
dtype = {"mun": str, "cause": str, "age_group": "Int64"}
out = pd.concat([pd.read_csv(p, sep="\t", dtype=dtype) for p in sm.input.years], ignore_index=True)
inside = out["mun"].isin(muns)
by_year = out.assign(inside=inside).groupby(["year", "inside"])["deaths"].sum().unstack(fill_value=0)
by_year.columns = ["outside_mesh" if not c else "inside_mesh" for c in by_year.columns]
by_year["outside_pct"] = 100 * by_year["outside_mesh"] / by_year.sum(axis=1)
print(by_year.to_string(), file=sys.stderr)
top = out[~inside].groupby("mun")["deaths"].sum().sort_values(ascending=False).head(15)
print(f"codes outside the mesh: {out.loc[~inside, 'mun'].nunique()}; largest: {top.to_dict()}", file=sys.stderr)
out.to_csv(sm.output[0], sep="\t", index=False, compression={"method": "gzip", "compresslevel": 6, "mtime": 0})
print(f"total {out['deaths'].sum():,} deaths, {len(out):,} rows", file=sys.stderr)
