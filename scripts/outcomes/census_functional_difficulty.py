"""Census 2022 counts of persons by degree of one functional difficulty per municipality (Snakemake script).

Input: the SIDRA API response of an outcome with `source: census2022` in config `outcomes.definitions` (table, variable
and classification there; one category of difficulty type x the degrees). Output data/census2022_<outcome>.tsv: mun
(6 digits), total (persons 2+ = the `total` degree category), cases (sum of the `cases` degree categories), and one
column per degree category (c<id>). Suppressed or missing values ("-", "X", "..") are 0 only for "-" (zero), else NaN.
"""
import json
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
o = sm.config["outcomes"]["definitions"][sm.wildcards.outcome]


def value(v):
    if v == "-":
        return 0.0
    try:
        return float(v)
    except (TypeError, ValueError):
        return np.nan


res = json.load(open(sm.input[0]))
if len(res) != 1:
    raise ValueError(f"expected one SIDRA variable, got {len(res)}")
cols = {}
for r in res[0]["resultados"]:
    cats = {cl["id"]: next(iter(cl["categoria"])) for cl in r["classificacoes"]}
    key = int(cats["623"])
    cols[f"c{key}"] = pd.Series({s["localidade"]["id"][:6]: value(s["serie"]["2022"]) for s in r["series"]})
t = pd.DataFrame(cols)
t.index.name = "mun"
t.insert(0, "total", t[f"c{o['total']}"])
t.insert(1, "cases", t[[f"c{c}" for c in o["cases"]]].sum(axis=1, min_count=len(o["cases"])))
t.reset_index().to_csv(sm.output[0], sep="\t", index=False, float_format="%.0f")
print(f"{sm.wildcards.outcome}: {len(t)} municipalities; total {t['total'].sum():,.0f}, cases {t['cases'].sum():,.0f} "
      f"({100 * t['cases'].sum() / t['total'].sum():.2f}%); missing cases {t['cases'].isna().sum()}; municipal prevalence "
      f"median {100 * (t['cases'] / t['total']).median():.2f}%", file=sys.stderr)
