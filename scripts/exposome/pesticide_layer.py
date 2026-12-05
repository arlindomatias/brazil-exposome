"""Pesticide-use layer of the municipal exposome from the Censo Agropecuário (Snakemake script).

Inputs: SIDRA JSON per agricultural census (config `agro_census`; number of farm establishments, total and "used
pesticides" in the census reference year). SIDRA "-" means zero; "X" (suppressed) and other codes are missing.
Each agricultural census is assigned to a census year (`year`): 2006 -> 2010, 2017 -> 2022.

Variables per municipality (current division, data/municipality_coordinates.tsv) and census year:
- pesticide_establishments: % of farm establishments that used pesticides;
- pesticide_establishment_density: farm establishments that used pesticides per 100 km² of official IBGE area (data/municipality_area.tsv);
- pesticide_poisoning_agricultural, pesticide_poisoning (config `pesticide_poisoning.agents`): confirmed SINAN
  poisonings per 100,000 person-years over +- `pesticide_poisoning.window` years of the census year
  (data/municipality_pesticide_poisoning.tsv; population = sum of the yearly totals of
  data/population_municipality_sex_age.tsv.gz); a census year whose window has no SINAN data (2000) is left empty.

Outputs results/layer_pesticides.tsv (mun, year, variables) and results/layer_pesticides_variables.tsv.
"""
import json
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.scriptdir)
from layer_summary import summarise  # noqa: E402

cfg = sm.config["agro_census"]
years = [int(y) for y in sm.params.years]
coords = pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str}).set_index("mun").sort_index()
muns = coords.index
area = pd.read_csv(sm.input.area, sep="\t", dtype={"mun": str}).set_index("mun")["area_km2"]


def value(x):
    if x == "-":
        return 0.0
    try:
        return float(x)
    except ValueError:
        return np.nan


layer = pd.DataFrame(index=pd.MultiIndex.from_product([muns, years], names=["mun", "year"]))
for name in ["pesticide_establishments", "pesticide_establishment_density"]:
    layer[name] = np.nan
sources = {}
for census, path in zip(sm.params.censuses, sm.input.census):
    c = cfg["censuses"][str(census)]
    res = json.load(open(path))
    if len(res) != 1:
        raise ValueError(f"{path}: expected one variable")
    by_cat = {}
    for r in res[0]["resultados"]:
        cat = [int(next(iter(cl["categoria"]))) for cl in r["classificacoes"] if cl["id"] == "12521"][0]
        by_cat[cat] = pd.Series({s["localidade"]["id"][:6]: value(next(iter(s["serie"].values()))) for s in r["series"]})
    t = pd.DataFrame(by_cat)
    extra = sorted(set(t.index) - set(muns))
    if extra:
        raise ValueError(f"census {census}: codes outside the mesh {extra[:5]}")
    total, used = t[int(c["total"])], t[int(c["used"])]
    y = int(c["year"])
    idx = pd.MultiIndex.from_product([t.index, [y]])
    pct = (100 * used / total).where(total > 0)
    layer.loc[idx, "pesticide_establishments"] = pct.to_numpy()
    layer.loc[idx, "pesticide_establishment_density"] = (100 * used / area.reindex(t.index)).to_numpy()
    sources[y] = f"IBGE Censo Agropecuário {census} (SIDRA table {c['table']})"
    print(f"census {census} -> {y}: {len(t)} municipalities, establishments {total.sum():,.0f}, used pesticides "
          f"{used.sum():,.0f} ({100 * used.sum() / total.sum():.1f}%); suppressed: total {total.isna().sum()}, "
          f"used {used.isna().sum()}; no establishments {(total == 0).sum()}", file=sys.stderr)

labels = {
    "pesticide_establishments": "Farm establishments that used pesticides (%)",
    "pesticide_establishment_density": "Farm establishments that used pesticides per 100 km²",
}
meta = []
for name, label in labels.items():
    for y in years:
        census = [k for k, c in cfg["censuses"].items() if int(c["year"]) == y]
        meta.append(dict(variable=name, domain="Pesticides", label=label, year=y, source=sources.get(y, ""),
                         note=(f"Agricultural census {census[0]} (reference year), assigned to the census year {y}"
                               if census else "No municipal pesticide table for this period")))

pc = sm.config["pesticide_poisoning"]
cases = pd.read_csv(sm.input.poisoning, sep="\t", dtype={"mun": str})
pop = pd.read_csv(sm.input.population, sep="\t", dtype={"mun": str}, usecols=["mun", "year", "population"])
pop = pop.groupby(["mun", "year"])["population"].sum()
w = int(pc["window"])
for y in years:
    span = list(range(y - w, y + w + 1))
    have = set(cases["year"]) & set(span)
    if not have:
        note = f"No SINAN exogenous-intoxication data for {span[0]}-{span[-1]} (series starts in {pc['first_year']})"
    elif have != set(span):
        raise ValueError(f"pesticide poisoning: years {sorted(set(span) - have)} missing for {y}")
    else:
        py = pop[pop.index.get_level_values("year").isin(span)].groupby("mun").sum().reindex(muns)
        prelim = [v for v in span if v > int(pc["final_last_year"])]
        note = (f"Confirmed intoxications (CLASSI_FIN 1) {span[0]}-{span[-1]}, municipality of residence, per 100,000 "
                "person-years; notifications grew strongly over time (reporting)"
                + (f"; {', '.join(map(str, prelim))} preliminary data" if prelim else ""))
    for name, a in pc["agents"].items():
        if have:
            c = cases[(cases["variable"] == name) & cases["year"].isin(span)].groupby("mun")["cases"].sum()
            rate = 1e5 * c.reindex(muns, fill_value=0) / py
            layer.loc[pd.MultiIndex.from_product([muns, [y]]), name] = rate.to_numpy()
        meta.append(dict(variable=name, domain="Pesticides", label=a["label"], year=y,
                         source="SINAN exogenous intoxication (IEXO), DATASUS", note=note))
meta = summarise(layer, pd.DataFrame(meta), years)
layer.reset_index().to_csv(sm.output.layer, sep="\t", index=False, float_format="%.4g")
meta.to_csv(sm.output.variables, sep="\t", index=False, float_format="%.4g")
with pd.option_context("display.width", 200, "display.max_columns", 20):
    print(meta.drop(columns=["label", "source", "note", "domain"]).to_string(index=False), file=sys.stderr)
