"""Resident population from the DATASUS POPSVS files (one zip per year, a dBase file inside).

Snakemake script. Each file has one row per municipality x sex x single age (0-79, 80 = 80 and over).
Writes data/population_uf_sex_age.tsv (year, uf, sex, age, population; uf = first 2 digits of the
municipality code) and results/population_by_year.tsv (year, population).
"""
import re
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.scriptdir)
from popsvs import read_popsvs_zip  # noqa: E402


frames = []
for path in sm.input.zips:
    year = 2000 + int(re.search(r"POPSBR(\d\d)\.zip$", path).group(1))
    df = read_popsvs_zip(path)
    if set(df["ANO"].astype(int)) != {year}:
        raise ValueError(f"{path}: ANO {sorted(df['ANO'].unique())} does not match the file name ({year})")
    df = pd.DataFrame({
        "year": year,
        "uf": df["COD_MUN"].str[:2],
        "sex": df["SEXO"].map({"1": "male", "2": "female"}),
        "age": df["IDADE"].astype(int),
        "population": df["POP"].astype(np.int64),
    })
    if df["sex"].isna().any():
        raise ValueError(f"{path}: unexpected SEXO codes")
    frames.append(df.groupby(["year", "uf", "sex", "age"], as_index=False)["population"].sum())
    print(f"{year}: {len(df):,} rows, population {df['population'].sum():,}", file=sys.stderr)

pop = pd.concat(frames, ignore_index=True)
pop.to_csv(sm.output.detail, sep="\t", index=False)
pop.groupby("year", as_index=False)["population"].sum().to_csv(sm.output.total, sep="\t", index=False)
