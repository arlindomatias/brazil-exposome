"""All years of the outcome deaths by state, sex and age group (open group above 80) in one table (Snakemake script):
concatenation of the per-year files of scripts/mortality/sim_outcomes_state_age.py, with a per-year summary in the log."""
import sys

import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
t = pd.concat([pd.read_csv(f, sep="\t", dtype={"uf": str, "age_group": "Int64"}) for f in sm.input])
t.to_csv(sm.output[0], sep="\t", index=False, compression={"method": "gzip", "compresslevel": 6, "mtime": 0})
print(t.groupby(["series", "year"])["deaths"].sum().unstack(0).to_string(), file=sys.stderr)
