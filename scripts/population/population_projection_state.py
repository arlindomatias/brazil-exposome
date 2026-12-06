"""IBGE population projections (revision 2024) by state, sex and 5-year age group up to the open group `top` (90+)
(Snakemake script).

Input: projecoes_2024_tab1_idade_simples.xlsx (one sheet; header on row 6: IDADE 0-90 with 90 = 90+, SEXO Ambos /
Homens / Mulheres, CÓD. 0 = Brazil, 1-5 = regions, 11-53 = states, then one column per year 2000-2070). Only the
states, men and women, and the years of config `population_projection.years` are kept. Used where the POPSVS open
group 80+ is too coarse (age-period-cohort models of the neurodegenerative outcomes).
Checks: the states add up to the Brazil rows of the file; the totals are compared with POPSVS (same state x year,
ages 60+) in the log.
Output: data/population_uf_sex_age_projection.tsv (year, uf, sex 1/2, age_group = lower bound, population).
"""
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config["population_projection"]
y0, y1 = (int(y) for y in cfg["years"])
width, top = int(cfg["age_groups"]["width"]), int(cfg["age_groups"]["top"])
years = list(range(y0, y1 + 1))

d = pd.read_excel(sm.input.xlsx, header=5)
d = d.rename(columns={"IDADE": "age", "SEXO": "sex_label", "CÓD.": "code"})
if d["age"].max() != 90 or top > 90:
    raise ValueError(f"unexpected ages (max {d['age'].max()}) or top group {top} above 90+")
d = d[d["sex_label"].isin(["Homens", "Mulheres"])].copy()
d["sex"] = d["sex_label"].map({"Homens": 1, "Mulheres": 2})
long = d.melt(id_vars=["age", "sex", "code"], value_vars=years, var_name="year", value_name="population")
long["year"] = long["year"].astype(int)
states = long[long["code"] >= 11]
brazil = long[long["code"] == 0].groupby(["year", "sex", "age"])["population"].sum()
diff = (states.groupby(["year", "sex", "age"])["population"].sum() - brazil).abs().max()
if diff > 0:
    raise ValueError(f"states do not add up to Brazil (max difference {diff})")
states = states.assign(uf=states["code"].astype(str), age_group=np.minimum(states["age"] // width * width, top))
out = states.groupby(["year", "uf", "sex", "age_group"], as_index=False)["population"].sum()
if out["uf"].nunique() != 27:
    raise ValueError(f"{out['uf'].nunique()} states")
out.to_csv(sm.output[0], sep="\t", index=False)

# Comparison with POPSVS (municipal estimates, 80+ open): ages 60+ per state and year
pop = pd.concat([c[c["age_group"] >= 60].assign(uf=lambda t: t["mun"].str[:2]).groupby(["year", "uf"])[
    "population"].sum() for c in pd.read_csv(sm.input.popsvs, sep="\t", dtype={"mun": str}, chunksize=2_000_000)])
pop = pop.groupby(level=[0, 1]).sum()
proj = out[out["age_group"] >= 60].groupby(["year", "uf"])["population"].sum()
ratio = (proj / pop).dropna()
print(f"{len(out):,} rows, {out['year'].min()}-{out['year'].max()}; Brazil {y0} {out[out['year'] == y0]['population'].sum():,}"
      f", {y1} {out[out['year'] == y1]['population'].sum():,}", file=sys.stderr)
print(f"ages 60+, IBGE projection / POPSVS by state x year: median {ratio.median():.3f}, range {ratio.min():.3f}-"
      f"{ratio.max():.3f}; Brazil by year: " + ", ".join(
          f"{y} {proj.xs(y).sum() / pop.xs(y).sum():.3f}" for y in (y0, 2010, 2022, y1) if y in years), file=sys.stderr)
