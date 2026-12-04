"""Life expectancy at birth per municipality (Snakemake script).

Input: the Ipeadata JSON of the Atlas do Desenvolvimento Humano series (config `life_expectancy.series`,
ADH_ESPVIDA: life expectancy at birth estimated from the census, indirect methods; years 1991, 2000, 2010).
Keeps the census years in config `life_expectancy.years`.

Outputs: data/life_expectancy_municipality.tsv (year, mun = first 6 digits of the IBGE code,
life_expectancy) and results/life_expectancy_summary.tsv (per year: Brazil and state-level values published
by the Atlas, municipal median, range, P5, P95, and the number of municipalities per class of config
`life_expectancy.breaks`). Fails if a municipality code is repeated within a year or a year is missing.
"""
import json
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config["life_expectancy"]
years = [int(y) for y in cfg["years"]]
breaks = [float(b) for b in cfg["breaks"]]

v = pd.DataFrame(json.load(open(sm.input[0]))["value"])
v["year"] = v["VALDATA"].str[:4].astype(int)
v = v[v["year"].isin(years)]
mun = v[v["NIVNOME"] == "Municípios"]
out = pd.DataFrame({"year": mun["year"], "mun": mun["TERCODIGO"].astype(str).str[:6],
                    "life_expectancy": mun["VALVALOR"].astype(float)}).sort_values(["year", "mun"])
if out.duplicated(["year", "mun"]).any():
    raise ValueError("repeated municipality codes")
if set(out["year"]) != set(years):
    raise ValueError(f"years missing in the series: {set(years) - set(out['year'])}")
out.to_csv(sm.output.municipality, sep="\t", index=False, float_format="%.2f")

edges = [-np.inf] + breaks + [np.inf]
labels = [f"< {breaks[0]:g}"] + [f"{a:g}–{b:g}" for a, b in zip(breaks, breaks[1:])] + [f">= {breaks[-1]:g}"]
rows = []
for y, g in out.groupby("year"):
    e = g["life_expectancy"]
    br = v[(v["year"] == y) & (v["NIVNOME"] == "Brasil")]["VALVALOR"].astype(float)
    st = v[(v["year"] == y) & (v["NIVNOME"] == "Estados")]["VALVALOR"].astype(float)
    counts = pd.cut(e, edges, labels=labels, right=False).value_counts().reindex(labels)
    rows.append(dict(year=y, brazil=float(br.iloc[0]), states_min=st.min(), states_max=st.max(),
                     municipalities=len(e), median=e.median(), minimum=e.min(), maximum=e.max(),
                     p5=e.quantile(0.05), p95=e.quantile(0.95),
                     **{f"n_{lab}": int(n) for lab, n in counts.items()}))
s = pd.DataFrame(rows)
s.to_csv(sm.output.summary, sep="\t", index=False, float_format="%.2f")
print(s.T.to_string(), file=sys.stderr)
