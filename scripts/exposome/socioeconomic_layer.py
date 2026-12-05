"""Socioeconomic layer of the municipal exposome (Snakemake script).

Per municipality (6-digit IBGE code, current division from data/municipality_coordinates.tsv) and census year:
- Atlas do Desenvolvimento Humano series (Ipeadata JSON in cache/atlas/) for the years of config
  `socioeconomic.atlas_years` (2000, 2010); `atlas_ratio` entries are numerator / denominator x 100;
- Census 2022 tables (IBGE SIDRA JSON in cache/census2022/, one file per variable) for 2022: a single value, or
  100 x sum(numerator categories) / sum(denominator categories) of classification `vary` (100 minus that with
  `complement`); income deflated to R$ of August 2010 with the IPCA index (cache/ipca.json, config
  `socioeconomic.deflator`);
- population density = POPSVS population of each census year / mesh area (inhabitants per km2).
SIDRA "-" means zero; "X", "..", "..." (suppressed or not available) are missing.

Outputs:
- results/layer_socioeconomic.tsv: mun, year, one column per variable (empty where the source has no value);
- results/layer_socioeconomic_variables.tsv: variable, domain, label, year, source, note, municipalities with a
  value, missing, mean, SD, P5, median, P95, Spearman with the previous census year (same municipalities).
"""
import json
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.params.popdir)
from popsvs import read_popsvs_zip  # noqa: E402
sys.path.insert(0, sm.scriptdir)
from layer_summary import summarise  # noqa: E402

cfg = sm.config["socioeconomic"]
spec = cfg["variables"]
years = [int(y) for y in sm.params.years]
atlas_years = [int(y) for y in cfg["atlas_years"]]

coords = pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str})
muns = pd.Index(sorted(coords["mun"]), name="mun")
area = coords.set_index("mun")["area_km2"]


def atlas_series(code):
    """Atlas DH series -> Series indexed by (year, mun), municipalities only."""
    v = pd.DataFrame(json.load(open(f"{sm.params.atlas_dir}/{code}.json"))["value"])
    v = v[v["NIVNOME"] == "Municípios"].copy()
    v["year"] = v["VALDATA"].str[:4].astype(int)
    v["mun"] = v["TERCODIGO"].astype(str).str[:6]
    if v.duplicated(["year", "mun"]).any():
        raise ValueError(f"{code}: repeated municipality codes")
    return v.set_index(["year", "mun"])["VALVALOR"].astype(float)


def sidra_value(x):
    if x == "-":
        return 0.0
    try:
        return float(x)
    except ValueError:  # "X", "..", "...": suppressed or not available
        return np.nan


def census2022(name, c):
    """One Census 2022 variable -> Series indexed by mun."""
    res = json.load(open(f"{sm.params.census_dir}/{name}.json"))
    if len(res) != 1:
        raise ValueError(f"{name}: expected one SIDRA variable, got {len(res)}")
    by_cat = {}
    for r in res[0]["resultados"]:
        cats = {cl["id"]: next(iter(cl["categoria"])) for cl in r["classificacoes"]}
        key = int(cats[str(c["vary"])]) if "vary" in c else None
        by_cat[key] = pd.Series({s["localidade"]["id"][:6]: sidra_value(s["serie"]["2022"]) for s in r["series"]})
    table = pd.DataFrame(by_cat)
    if "vary" not in c:
        value = table[None]
    else:
        missing = set(c["numerator"] + c["denominator"]) - set(table.columns)
        if missing:
            raise ValueError(f"{name}: categories {missing} missing from the SIDRA response")
        value = 100 * table[c["numerator"]].sum(axis=1, min_count=1) / table[c["denominator"]].sum(axis=1, min_count=1)
        if c.get("complement"):
            value = 100 - value
    if c.get("deflate"):
        value = value * deflator
    return value


ipca = json.load(open(sm.input.ipca))[0]["resultados"][0]["series"][0]["serie"]
d = cfg["deflator"]
deflator = float(ipca[str(d["to"])]) / float(ipca[str(d["from"])])
print(f"Income deflator IPCA {d['from']} -> {d['to']}: {deflator:.5f}", file=sys.stderr)

layer = pd.DataFrame(index=pd.MultiIndex.from_product([muns, years], names=["mun", "year"]))
meta = []
for name, v in spec.items():
    col = pd.Series(np.nan, index=layer.index)
    sources = {}
    if "atlas" in v or "atlas_ratio" in v:
        if "atlas_ratio" in v:
            num, den = (atlas_series(c) for c in v["atlas_ratio"])
            s = 100 * num / den
            src = f"Atlas DH (Ipeadata {v['atlas_ratio'][0]} / {v['atlas_ratio'][1]})"
        else:
            s = atlas_series(v["atlas"])
            src = f"Atlas DH (Ipeadata {v['atlas']})"
        for y in atlas_years:
            vals = s.loc[y]
            extra = set(vals.index) - set(muns)
            if extra:
                raise ValueError(f"{name} {y}: municipality codes outside the mesh: {sorted(extra)[:5]}")
            col.loc[pd.MultiIndex.from_product([vals.index, [y]])] = vals.values
            sources[y] = src
    if "census2022" in v:
        c = v["census2022"]
        vals = census2022(name, c)
        extra = set(vals.index) - set(muns)
        if extra:
            raise ValueError(f"{name} 2022: municipality codes outside the mesh: {sorted(extra)[:5]}")
        col.loc[pd.MultiIndex.from_product([vals.index, [2022]])] = vals.values
        sources[2022] = f"Census 2022 (SIDRA table {c['table']}, variable {c['variable']})"
    layer[name] = col
    for y in years:
        meta.append(dict(variable=name, domain=v["domain"], label=v["label"], year=y,
                         source=sources.get(y, ""), note=v.get("note", "")))

# population density from the POPSVS population of each census year
zips = dict(zip(years, sm.input.popsvs))
dens = pd.Series(np.nan, index=layer.index)
for y in years:
    raw = read_popsvs_zip(zips[y])
    pop = raw["POP"].astype(np.int64).groupby(raw["COD_MUN"].str[:6]).sum()
    extra = set(pop.index) - set(muns)
    if extra:
        raise ValueError(f"POPSVS {y}: municipality codes outside the mesh: {sorted(extra)[:5]}")
    vals = pop / area.reindex(pop.index)
    dens.loc[pd.MultiIndex.from_product([vals.index, [y]])] = vals.values
    meta.append(dict(variable="population_density", domain="Urbanisation", label="Population density (per km²)",
                     year=y, source=f"DATASUS POPSVS {y} / IBGE mesh area", note=""))
layer["population_density"] = dens

# summaries per variable x year (shared helper)
meta = summarise(layer, pd.DataFrame(meta), years)

layer.reset_index().to_csv(sm.output.layer, sep="\t", index=False, float_format="%.4g")
meta.to_csv(sm.output.variables, sep="\t", index=False, float_format="%.4g")
with pd.option_context("display.width", 200, "display.max_columns", 20):
    print(meta.drop(columns=["label", "source", "note", "domain"]).to_string(index=False), file=sys.stderr)
