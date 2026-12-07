"""Merge the yearly CEAF tables (scripts/pharmacy/ceaf_by_municipality.py) by competence (Snakemake script).

The same competence can appear in files of later processing years (late records): rows are summed over all files.
Outputs: data/neurodegenerative_diseases/ceaf_dispensing.tsv.gz (competence year x municipality x sex x age group x
ICD-10 x drug; month summed, tpapac kept) and results/neurodegenerative_diseases/ceaf_summary.tsv (Brazil, competence
year x outcome of config `outcomes.definitions` with `codes` plus `all_ceaf`: records = patient-drug-months,
initial = initial authorisations (tpapac 1), amount in BRL, drugs = distinct procedures).
"""
import sys

import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
KEYS = ["cmp_year", "mun", "sex", "age_group", "icd", "drug", "tpapac"]
lo, hi = sm.params.years
DT = {"mun": "category", "drug": "category", "icd": "category", "tpapac": "category", "sex": "int8",
      "cmp_year": "int16", "age_group": "float32", "records": "int32", "amount": "float64"}
parts = []
for f in sm.input.years:   # month summed per file first (memory: ~3.5 M rows per file)
    t = pd.read_csv(f, sep="\t", dtype=DT, usecols=lambda c: c != "cmp_month")
    t = t[t["cmp_year"].between(lo, hi)]
    for k in ["mun", "drug", "icd", "tpapac"]:
        t[k] = t[k].astype(str)
    parts.append(t.groupby(KEYS, dropna=False, observed=True)[["records", "amount"]].sum().reset_index())
    print(f"{f}: {len(t):,} rows -> {len(parts[-1]):,}", file=sys.stderr)
d = pd.concat(parts).groupby(KEYS, dropna=False)[["records", "amount"]].sum().reset_index()
d.to_csv(sm.output.table, sep="\t", index=False, float_format="%.2f",
         compression={"method": "gzip", "compresslevel": 6, "mtime": 0})
rows = []
for name, o in sm.config["outcomes"]["definitions"].items():
    if "codes" not in o:
        continue
    s = d[d["icd"].isin(o["codes"])]
    g = s.groupby("cmp_year").agg(records=("records", "sum"), amount=("amount", "sum"), drugs=("drug", "nunique"))
    g["initial"] = s[s["tpapac"] == "1"].groupby("cmp_year")["records"].sum()
    rows.append(g.reset_index().assign(outcome=name))
a = d.groupby("cmp_year").agg(records=("records", "sum"), amount=("amount", "sum")).reset_index()
rows.append(a.assign(outcome="all_ceaf"))
s = pd.concat(rows)[["outcome", "cmp_year", "records", "initial", "amount", "drugs"]]
s.to_csv(sm.output.summary, sep="\t", index=False, float_format="%.6g")
print(s[s["cmp_year"].isin([lo, 2015, hi])].to_string(), file=sys.stderr)
