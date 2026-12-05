"""Ethnicity layer of the municipal exposome: colour or race of the resident population (Snakemake script).

Inputs: SIDRA JSON responses (config `ethnicity.queries`: table x periods; variable 93 resident population,
classification 86 colour or race, all categories, municipalities). Each census year takes its values from the query
in `ethnicity.use`. Share of a category = category / "Total" x 100 (the total includes the undeclared). SIDRA "-" means zero; "X", ".." and "..." are missing.

Checks (logged, and failing when they do not hold): the listed categories never exceed the total (up to 5 persons:
the 2000 figures are sample-expanded and rounded per category). Table 9605 has no "Sem declaração" category, but its
total includes the undeclared (6,608 persons in 2010, 11,119 in 2022), so the five shares may add up to slightly less
than 100. The 2010 values of the two tables (136 = sample, 9605 = universe) are compared: max absolute difference of
the shares (logged only). The 2000 figures are sample-expanded (colour or race was a sample question in 2000); 2010
and 2022 are universe counts.

Outputs results/layer_ethnicity.tsv (mun, year, one column per category) and results/layer_ethnicity_variables.tsv.
"""
import json
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.scriptdir)
from layer_summary import summarise  # noqa: E402

cfg = sm.config["ethnicity"]
years = [int(y) for y in sm.params.years]
muns = pd.Index(sorted(pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str})["mun"]), name="mun")


def value(x):
    if x == "-":
        return 0.0
    try:
        return float(x)
    except (TypeError, ValueError):
        return np.nan


def read(path):
    """SIDRA response -> {year: DataFrame municipality x category name (counts)}."""
    res = json.load(open(path))
    out = {}
    for r in res[0]["resultados"]:
        [cat] = [next(iter(cl["categoria"].values())) for cl in r["classificacoes"] if cl["id"] == "86"]
        for s in r["series"]:
            for y, v in s["serie"].items():
                out.setdefault(int(y), {}).setdefault(cat, {})[s["localidade"]["id"][:6]] = value(v)
    return {y: pd.DataFrame(d) for y, d in out.items()}


tables = {q: read(p) for q, p in zip(sm.params.queries, sm.input.queries)}
cats = {k: v["name"] for k, v in cfg["categories"].items()}


def shares(t, label):
    extra = sorted(set(t.index) - set(muns))
    if extra:
        raise ValueError(f"{label}: codes outside the mesh {extra[:5]}")
    parts = t.drop(columns=["Total"]).sum(axis=1, min_count=1)
    excess = (parts - t["Total"]).max()
    undeclared = (t["Total"] - parts).clip(lower=0)
    print(f"{label}: {len(t)} municipalities, categories {list(t.columns)}; categories above the total by at most "
          f"{excess:.0f}; not in any listed category: {undeclared.sum():,.0f} persons, max "
          f"{(undeclared / t['Total']).max() * 100:.2f}% of a municipality", file=sys.stderr)
    if excess > 5:  # sample-expanded counts (2000) are rounded per category: a few persons of difference
        raise ValueError(f"{label}: categories add up to more than the total")
    return t[list(cats.values())].div(t["Total"], axis=0).mul(100).set_axis(list(cats), axis=1).where(t["Total"] > 0)


layer = pd.DataFrame(index=pd.MultiIndex.from_product([muns, years], names=["mun", "year"]), columns=list(cats),
                     dtype=float)
sources = {}
for y in years:
    q = cfg["use"].get(y) or cfg["use"].get(str(y))
    if q is None:
        continue
    t = tables[q][y]
    sh = shares(t, f"{q} {y}")
    layer.loc[pd.MultiIndex.from_product([sh.index, [y]]), list(cats)] = sh.to_numpy()
    tot = t[list(cats.values())].sum() / t["Total"].sum() * 100
    print(f"{y} Brazil: " + ", ".join(f"{k} {v:.2f}%" for k, v in zip(cats, tot)), file=sys.stderr)
    sources[y] = f"IBGE Census {y}, SIDRA table {cfg['queries'][q]['table']}"

# 2010 in both tables
both = [q for q, t in tables.items() if 2010 in t]
if len(both) == 2:
    a, b = (shares(tables[q][2010], f"{q} 2010 (check)") for q in both)
    common = a.index.intersection(b.index)
    d = (a.loc[common] - b.loc[common]).abs().max()
    print(f"2010 shares, {both[0]} vs {both[1]} ({len(common)} municipalities): max |diff| "
          f"{d.round(3).to_dict()}", file=sys.stderr)

meta = []
for name, c in cfg["categories"].items():
    for y in years:
        meta.append(dict(variable=name, domain="Ethnicity", label=c["label"], year=y, source=sources.get(y, ""),
                         note=f"IBGE colour or race category \"{c['name']}\" (self-declared) / total resident "
                              "population, which includes the undeclared; "
                              + ("sample-expanded (sample question in 2000)" if y == 2000 else "universe")
                              + (f"; {c['notes'][y]}" if y in c.get("notes", {}) else "")))
meta = summarise(layer, pd.DataFrame(meta), years)
layer.reset_index().to_csv(sm.output.layer, sep="\t", index=False, float_format="%.4g")
meta.to_csv(sm.output.variables, sep="\t", index=False, float_format="%.4g")
with pd.option_context("display.width", 200, "display.max_columns", 20):
    print(meta.drop(columns=["label", "source", "note", "domain"]).to_string(index=False), file=sys.stderr)
