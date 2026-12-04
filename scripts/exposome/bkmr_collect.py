"""Concatenate the per-site BKMR tables (data/bkmr/{slug}_{table}.tsv) into results/bkmr_{table}.tsv."""
import sys

import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
for table, out in sm.output.items():
    d = pd.concat([pd.read_csv(f"data/bkmr/{slug}_{table}.tsv", sep="\t") for slug in sm.params.slugs])
    d.to_csv(out, sep="\t", index=False, float_format="%.5g")
    print(f"{table}: {len(d)} rows", file=sys.stderr)
