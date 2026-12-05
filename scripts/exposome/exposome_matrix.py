"""Municipal exposome matrix (Snakemake script).

Joins, per municipality (first 6 digits of the IBGE code, 5,570 current municipalities):
- Atlas do Desenvolvimento Humano series (config `exposome.atlas`; Ipeadata JSON in cache/atlas/, census
  years `exposome.years`; a `ratio` entry is numerator / denominator x 100);
- population density = population of each census year (POPSVS zip of that year; fixed 2026-12-05: before, the
  closest year in data/municipality_deaths_pop_age.tsv was used, which has only 2000 and 2024, so 2010 repeated
  2000) / area (data/municipality_coordinates.tsv, from the IBGE mesh), inhabitants per km2;
- satellite PM2.5 (data/municipality_pm25.tsv; mean of the grid years within 2 years of each census year) and
  MapBiomas land cover shares (data/municipality_land_cover.tsv; census years), domains "Air pollution" and
  "Land use" (added 2026-12-04);
- recent climate per municipality (results/climate_municipality.tsv: INMET automatic stations interpolated to
  the centroid; the same values are used for both census years: climate changes little);
- death-certificate indicators (data/municipality_certificate_indicators.tsv: % hospital deaths, % unspecified
  site; same values for both years).

Outputs:
- data/exposome_long.tsv: mun, year, variable, value (all years);
- results/exposome_matrix.tsv: one row per municipality, one column per variable, for `exposome.matrix_year`;
- results/exposome_variables.tsv: variable, domain, label, source, year, municipalities with a value, missing,
  mean, SD, P5, median, P95, skewness (raw values).
Correlations between the variables: exposome_correlation.py.
Municipalities created after the census have no Atlas values (missing, counted).
"""
import json
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.params.popdir)
from popsvs import read_popsvs_zip  # noqa: E402
cfg = sm.config["exposome"]
years = [int(y) for y in cfg["years"]]
myear = int(cfg["matrix_year"])

coords = pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str})
muns = coords["mun"]


def atlas_series(code):
    v = pd.DataFrame(json.load(open(f"{sm.params.atlas_dir}/{code}.json"))["value"])
    v = v[v["NIVNOME"] == "Municípios"].copy()
    v["year"] = v["VALDATA"].str[:4].astype(int)
    v["mun"] = v["TERCODIGO"].astype(str).str[:6]
    if v.duplicated(["year", "mun"]).any():
        raise ValueError(f"{code}: repeated municipality codes")
    return v.set_index(["year", "mun"])["VALVALOR"].astype(float)


meta, rows = [], []
for name, spec in cfg["atlas"].items():
    if "ratio" in spec:
        num, den = (atlas_series(c) for c in spec["ratio"])
        s = 100 * num / den
        source = f"Atlas DH ({spec['ratio'][0]} / {spec['ratio'][1]})"
    else:
        s = atlas_series(spec["code"])
        source = f"Atlas DH ({spec['code']})"
    for y in years:
        rows.append(pd.DataFrame({"mun": s.loc[y].index, "year": y, "variable": name, "value": s.loc[y].values}))
    meta.append(dict(variable=name, domain=spec["domain"], label=spec["label"], source=source, year=myear))

# population density, from the POPSVS population of each census year (one zip per census year)
area = coords.set_index("mun")["area_km2"]
zips = dict(zip(sm.params.census_years, sm.input.popsvs))
for y in years:
    raw = read_popsvs_zip(zips[y])
    pop = raw["POP"].astype(np.int64).groupby(raw["COD_MUN"].str[:6]).sum()
    dens = pop / area.reindex(pop.index)
    rows.append(pd.DataFrame({"mun": dens.index, "year": y, "variable": "population_density", "value": dens.values}))
meta.append(dict(variable="population_density", domain="Urbanisation", label="Population density (per km²)",
                 source="POPSVS population of the census year / IBGE mesh area", year=myear))

# air pollution: satellite PM2.5 (data/municipality_pm25.tsv), mean of the grid years within +-2 of each census
# year (a census year without grid years gets no value)
pm = pd.read_csv(sm.input.pm25, sep="\t", dtype={"mun": str})
pcfg = sm.config["pm25"]
for y in years:
    sel = pm[(pm["year"] - y).abs() <= 2]
    if sel.empty:
        continue
    v = sel.groupby("mun")["pm25"].mean()
    rows.append(pd.DataFrame({"mun": v.index, "year": y, "variable": "pm25", "value": v.values}))
pmy = [y for y in pcfg["years"] if abs(y - myear) <= 2]
meta.append(dict(variable="pm25", domain="Air pollution", label="PM2.5, satellite (µg/m³)",
                 source=f"ACAG SatPM V6.GL.03, mean {min(pmy)}-{max(pmy)}", year=myear))

# land use: MapBiomas share of the municipality's area (data/municipality_land_cover.tsv), census years only
lc = pd.read_csv(sm.input.land_cover, sep="\t", dtype={"mun": str})
for var, spec in sm.config["land_cover"]["groups"].items():
    for y in years:
        c = lc[(lc["variable"] == var) & (lc["year"] == y)]
        rows.append(pd.DataFrame({"mun": c["mun"], "year": y, "variable": var, "value": c["value"]}))
    meta.append(dict(variable=var, domain="Land use", label=spec["label"], source="MapBiomas Collection 11",
                     year=myear))

# climate (recent) and certificate indicators: the same value for every census year
clim = pd.read_csv(sm.input.climate, sep="\t", dtype={"mun": str})
for var, spec in sm.config["climate"]["stations"]["variables"].items():
    c = clim[clim["variable"] == var]
    for y in years:
        rows.append(pd.DataFrame({"mun": c["mun"], "year": y, "variable": var, "value": c["value"]}))
    yrs = sm.config["climate"]["stations"]["years"]
    meta.append(dict(variable=var, domain="Climate", label=f"{spec['label']} ({spec['unit']})",
                     source=f"INMET automatic stations {min(yrs)}-{max(yrs)}, interpolated", year=myear))
cert = pd.read_csv(sm.input.certificate, sep="\t", dtype={"mun": str})
cy = cfg["certificate_years"]
for var, label in [("hospital_deaths", "Cancer deaths in hospital (%)"),
                   ("unspecified_site", "Unspecified cancer site, C76–C80 (%)")]:
    for y in years:
        rows.append(pd.DataFrame({"mun": cert["mun"], "year": y, "variable": var, "value": cert[var]}))
    meta.append(dict(variable=var, domain="Care and registration", label=label,
                     source=f"SIM death certificates {cy[0]}-{cy[1]}", year=myear))

long = pd.concat(rows, ignore_index=True)
long = long[long["mun"].isin(muns)]
long.sort_values(["variable", "year", "mun"]).to_csv(sm.output.long, sep="\t", index=False, float_format="%.5g")

# variables grouped by domain (domains in order of first appearance, variables in config order within each)
dom_order = list(dict.fromkeys(m["domain"] for m in meta))
meta = sorted(meta, key=lambda m: dom_order.index(m["domain"]))
order = [m["variable"] for m in meta]
wide = (long[long["year"] == myear].pivot(index="mun", columns="variable", values="value")
        .reindex(index=muns, columns=order))
wide.insert(0, "uf", coords.set_index("mun")["uf"].reindex(wide.index))
wide.reset_index().to_csv(sm.output.matrix, sep="\t", index=False, float_format="%.5g")

X = wide[order]
desc = pd.DataFrame(meta)
desc["municipalities"] = X.notna().sum().values
desc["missing"] = X.isna().sum().values
desc["mean"] = X.mean().values
desc["sd"] = X.std().values
desc["p5"] = X.quantile(0.05).values
desc["median"] = X.median().values
desc["p95"] = X.quantile(0.95).values
desc["skewness"] = X.skew().values
desc.to_csv(sm.output.variables, sep="\t", index=False, float_format="%.4g")
print(desc[["variable", "municipalities", "missing", "median", "skewness"]].to_string(), file=sys.stderr)
