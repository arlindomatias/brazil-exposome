"""Physical layer of the municipal exposome: geography and climate (Snakemake script).

Per municipality (6-digit IBGE code, data/municipality_coordinates.tsv) and census year:
- latitude, longitude: polygon centroid of the IBGE mesh (time-invariant, repeated in every census year);
- altitude_mean, altitude_sd: mean and SD of the WorldClim 30" elevation cells inside the municipality
  (data/municipality_elevation.tsv; time-invariant);
- climate variables of config `climate.variables` (mean, maximum and minimum temperature, annual temperature range,
  humidity, radiation, rainfall, dry months): BR-DWGD annual values (data/municipality_climate.tsv) averaged over
  the years within +- config `climate.window` of the census year (fails if a year is missing);
- <variable>_normal: mean of the annual values over the normal period (params `normal`, 1991-2020; time-invariant).

Outputs results/layer_physical.tsv (mun, year, variables) and results/layer_physical_variables.tsv.
"""
import sys

import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.scriptdir)
from layer_summary import summarise  # noqa: E402

cfg = sm.config["climate"]
years = [int(y) for y in sm.params.years]
normal = [int(y) for y in sm.params.normal]
coords = pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str}).set_index("mun").sort_index()
muns = coords.index
layer = pd.DataFrame(index=pd.MultiIndex.from_product([muns, years], names=["mun", "year"]))
meta = []


def constant(name, values, label, source, note=""):
    """Time-invariant variable: the same value in every census year."""
    if values.reindex(muns).isna().any():
        raise ValueError(f"{name}: {values.reindex(muns).isna().sum()} municipalities without a value")
    layer[name] = values.reindex(layer.index.get_level_values("mun")).to_numpy()
    for y in years:
        meta.append(dict(variable=name, domain="Geography" if not name.endswith("_normal") else "Climate",
                         label=label, year=y, source=source, note=note))


src_mesh = "IBGE municipality mesh (API v3 malhas), polygon centroid"
constant("latitude", coords["lat"], "Latitude of the centroid (decimal degrees)", src_mesh, "Time-invariant")
constant("longitude", coords["lon"], "Longitude of the centroid (decimal degrees)", src_mesh, "Time-invariant")
elev = pd.read_csv(sm.input.elevation, sep="\t", dtype={"mun": str}).set_index("mun")
src_elev = "WorldClim 2.1 elevation, 30 arc-seconds (SRTM-derived)"
note_elev = (f"Time-invariant; cells whose centre is inside the polygon ({(elev['method'] == 'nearest_cell').sum()} "
             f"municipalities from the nearest cell)")
constant("altitude_mean", elev["altitude_mean"], "Mean altitude (m)", src_elev, note_elev)
constant("altitude_sd", elev["altitude_sd"].fillna(0.0), "Altitude SD within the municipality (m; relief)", src_elev,
         note_elev + "; 0 when a single cell")

cl = pd.read_csv(sm.input.climate, sep="\t", dtype={"mun": str})
cvars = list(cfg["variables"])
window = int(cfg["window"])
src_clim = "BR-DWGD v3.2.4 (Xavier et al.; 0.1° grid, area-weighted)"
temp_note = "; (Tmax + Tmin) / 2, about 1 °C above the mean of hourly readings"
for y in years:
    span = list(range(y - window, y + window + 1))
    missing = set(span) - set(cl["year"])
    if missing:
        raise ValueError(f"climate: years {sorted(missing)} missing for the census year {y}")
    m = cl[cl["year"].isin(span)].groupby("mun")[cvars].mean()
    for col in cvars:
        layer.loc[pd.MultiIndex.from_product([m.index, [y]]), col] = m[col].to_numpy()
for name in cvars:
    for y in years:
        meta.append(dict(variable=name, domain="Climate", label=cfg["variables"][name]["label"], year=y,
                         source=src_clim, note=f"Mean of {y - window}-{y + window}"
                         + (temp_note if name == "temperature" else "")))

missing = set(normal) - set(cl["year"])
if missing:
    raise ValueError(f"climate normal: years {sorted(missing)} missing")
nm = cl[cl["year"].isin(normal)].groupby("mun")[cvars].mean()
for name in cvars:
    constant(f"{name}_normal", nm[name], f"{cfg['variables'][name]['label']}, normal {normal[0]}-{normal[-1]}",
             src_clim,
             f"Time-invariant; mean of the annual values {normal[0]}-{normal[-1]}"
             + (temp_note if name == "temperature" else ""))

meta = summarise(layer, pd.DataFrame(meta), years)
layer.reset_index().to_csv(sm.output.layer, sep="\t", index=False, float_format="%.5g")
meta.to_csv(sm.output.variables, sep="\t", index=False, float_format="%.4g")
with pd.option_context("display.width", 200, "display.max_columns", 20, "display.max_rows", 100):
    print(meta.drop(columns=["label", "source", "note", "domain"]).to_string(index=False), file=sys.stderr)
