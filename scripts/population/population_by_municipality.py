"""Analysis copy of the POPSVS population: municipality x year x sex x 5-year age group (Snakemake script).

Reads one POPSBRyy.zip per year (params `years`; single ages 0-80, 80 = 80+) with the shared reader
scripts/population/popsvs.py and groups ages by config `population.age_groups` (width, top = open group).
Municipality = first 6 digits of COD_MUN. Checks: every year has the same municipalities as the IBGE mesh
(data/municipality_coordinates.tsv), sexes are 1 and 2 only, grouped total = total of the file.

Output data/population_municipality_sex_age.tsv.gz: mun, year, sex (1 male, 2 female), age_group (lower bound of the
group in years; the top group is open), population. Kept in the repository (SSD) so analyses do not read $DATA.
"""
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.params.popdir)
from popsvs import read_popsvs_zip  # noqa: E402

groups = sm.config["population"]["age_groups"]
width, top = int(groups["width"]), int(groups["top"])
muns = set(pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str})["mun"])
parts = []
for y, path in zip(sm.params.years, sm.input.popsvs):
    raw = read_popsvs_zip(path)
    d = pd.DataFrame({"mun": raw["COD_MUN"].str[:6], "year": int(y), "sex": raw["SEXO"].astype(int),
                      "age_group": np.minimum(raw["IDADE"].astype(int) // width * width, top),
                      "population": raw["POP"].astype(np.int64)})
    if set(d["sex"]) != {1, 2}:
        raise ValueError(f"{path}: sex codes {sorted(set(d['sex']))}")
    if set(d["mun"]) != muns:
        raise ValueError(f"{path}: municipalities differ from the mesh ({len(set(d['mun']) ^ muns)} codes)")
    g = d.groupby(["mun", "year", "sex", "age_group"], as_index=False)["population"].sum()
    if g["population"].sum() != d["population"].sum():
        raise ValueError(f"{path}: grouped total differs")
    print(f"{y}: {g['population'].sum():,} persons, {len(g):,} rows", file=sys.stderr)
    parts.append(g)
out = pd.concat(parts, ignore_index=True)
out.to_csv(sm.output[0], sep="\t", index=False, compression={"method": "gzip", "compresslevel": 6, "mtime": 0})
print(f"total {len(out):,} rows; age groups {sorted(out['age_group'].unique())}", file=sys.stderr)
