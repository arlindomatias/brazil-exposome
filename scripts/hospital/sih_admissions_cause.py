"""Compact SUS admission table for the outcome analyses (Snakemake script).

From the per-year tables of scripts/hospital/sih_admissions_year.py (year, mun, sex, age_group up to 80+, 3-character
main diagnosis): the main diagnoses that are codes of an outcome of config `outcomes.definitions` or start with a
non-empty prefix of a reference series (`outcomes.asr.reference`, e.g. R = ill-defined) are kept; every other diagnosis
is summed into cause "*", so the all-admissions series (prefix "") still adds up. The full merged table (4-5 million
cells a year) would not fit in memory; this one has the layout of the death table
(data/deaths_municipality_sex_age_cause.tsv.gz) with `admissions` in place of `deaths`.
Output: data/<group>/admissions_municipality_sex_age_cause.tsv.gz (year, mun, sex, age_group, cause, admissions).
"""
import sys

import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config["outcomes"]
# Default: outcome codes + reference prefixes. The control-outcome table (rule sih_admissions_cause_controls) passes
# params.codes / params.prefixes instead.
params = getattr(sm, "params", None)
if params is not None and hasattr(params, "prefixes"):
    codes, prefixes = set(params.codes), tuple(params.prefixes)
else:
    codes = {c for o in cfg["definitions"].values() for c in o.get("codes", [])}
    prefixes = tuple(p for r in cfg["asr"]["reference"].values() for p in r["prefixes"] if p)
keys = ["year", "mun", "sex", "age_group", "cause"]
parts = []
for path in sm.input:
    t = pd.read_csv(path, sep="\t", dtype={"mun": str, "diagnosis": str, "age_group": "float"},
                    usecols=["year", "mun", "sex", "age_group", "diagnosis", "admissions"])
    keep = t["diagnosis"].isin(codes) | t["diagnosis"].str.startswith(prefixes)
    t["cause"] = t["diagnosis"].where(keep, "*")
    g = t.groupby(keys, dropna=False)["admissions"].sum().reset_index()
    if g["admissions"].sum() != t["admissions"].sum():
        raise ValueError(f"{path}: admissions lost in the aggregation")
    parts.append(g)
    print(f"{path}: {int(t['admissions'].sum()):,} admissions, {int(t.loc[keep, 'admissions'].sum()):,} with a kept "
          f"code; {len(g):,} rows", file=sys.stderr)
out = pd.concat(parts)
out["age_group"] = out["age_group"].astype("Int64")
out.to_csv(sm.output[0], sep="\t", index=False, compression={"method": "gzip", "compresslevel": 6, "mtime": 0})
