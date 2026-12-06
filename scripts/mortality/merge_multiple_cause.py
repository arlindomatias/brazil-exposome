"""All years of the SIM multiple-cause outcome counts in one table (Snakemake script): concatenation of
data/neurodegenerative_diseases/sim_multiple_cause/<year>.tsv.gz -> data/neurodegenerative_diseases/deaths_multiple_cause.tsv.gz (year, mun, sex, age_group, outcome,
deaths, underlying), with a per-year summary in the log."""
import sys

import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
t = pd.concat([pd.read_csv(f, sep="\t", dtype={"mun": str}) for f in sm.input])
t.to_csv(sm.output[0], sep="\t", index=False, compression={"method": "gzip", "compresslevel": 6, "mtime": 0})
s = t.groupby(["outcome", "year"])[["deaths", "underlying"]].sum()
s["underlying_pct"] = (100 * s["underlying"] / s["deaths"]).round(1)
print(s.to_string(), file=sys.stderr)
