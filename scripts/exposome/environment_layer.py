"""Environment layer of the municipal exposome (Snakemake script).

Per municipality (6-digit IBGE code, current division from data/municipality_coordinates.tsv) and census year:
- PM2.5 (data/municipality_pm25.tsv, annual municipal means of the ACAG SatPM grids): mean of the years within
  +- config `pm25.window` of the census year;
- land cover (data/municipality_land_cover.tsv, MapBiomas, % of the mapped area per group): the census year itself;
  MapBiomas codes outside the IBGE mesh (lagoons 430000, 510183) are dropped;
- climate (data/municipality_climate.tsv, BR-DWGD annual values): mean of the years within +- `climate.window`.
A census year needs every year of its window (fails otherwise).

Outputs:
- results/layer_environment.tsv: mun, year, one column per variable;
- results/layer_environment_variables.tsv: same columns as the socioeconomic dictionary (scripts/exposome/layer_summary.py).
"""
import sys

import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.scriptdir)
from layer_summary import summarise  # noqa: E402

cfg = sm.config
years = [int(y) for y in sm.params.years]
muns = pd.Index(sorted(pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str})["mun"]), name="mun")
layer = pd.DataFrame(index=pd.MultiIndex.from_product([muns, years], names=["mun", "year"]))
meta = []


def window_mean(table, columns, window, source, note_fmt):
    """Mean of the annual values within +- window of each census year -> columns of `layer`."""
    for y in years:
        span = list(range(y - window, y + window + 1))
        missing = set(span) - set(table["year"])
        if missing:
            raise ValueError(f"{source}: years {sorted(missing)} missing for the census year {y}")
        m = table[table["year"].isin(span)].groupby("mun")[columns].mean()
        for col in columns:
            layer.loc[pd.MultiIndex.from_product([m.index, [y]]), col] = m[col].values
    return {y: note_fmt.format(first=y - window, last=y + window) for y in years}


pm = pd.read_csv(sm.input.pm25, sep="\t", dtype={"mun": str})
notes = window_mean(pm, ["pm25"], int(cfg["pm25"]["window"]), "PM2.5", "Mean of {first}-{last}")
for y in years:
    meta.append(dict(variable="pm25", domain="Air pollution", label="PM2.5, annual mean (µg/m³)", year=y,
                     source="ACAG/WashU SatPM V6.GL.03 (0.01° grid)", note=notes[y]))

lc = pd.read_csv(sm.input.land_cover, sep="\t", dtype={"mun": str})
outside = sorted(set(lc["mun"]) - set(muns))
print(f"MapBiomas codes outside the mesh, dropped: {outside}", file=sys.stderr)
lc = lc[lc["mun"].isin(muns)]
for name, g in cfg["land_cover"]["groups"].items():
    for y in years:
        s = lc[(lc["variable"] == name) & (lc["year"] == y)].set_index("mun")["value"]
        if s.empty:
            raise ValueError(f"land cover {name}: no values for {y}")
        layer.loc[pd.MultiIndex.from_product([s.index, [y]]), name] = s.values
        meta.append(dict(variable=name, domain="Land use", label=g["label"], year=y,
                         source="MapBiomas Collection 11", note=f"{y} land cover; class 0 (not observed) excluded"))

cl = pd.read_csv(sm.input.climate, sep="\t", dtype={"mun": str})
cvars = list(cfg["climate"]["variables"])
notes = window_mean(cl, cvars, int(cfg["climate"]["window"]), "climate", "Mean of {first}-{last}")
for name in cvars:
    for y in years:
        note = notes[y]
        if name == "temperature":
            note += "; (Tmax + Tmin) / 2, about 1 °C above the mean of hourly readings"
        meta.append(dict(variable=name, domain="Climate", label=cfg["climate"]["variables"][name]["label"], year=y,
                         source="BR-DWGD v3.2.4 (Xavier et al.; 0.1° grid, area-weighted)", note=note))

meta = summarise(layer, pd.DataFrame(meta), years)
layer.reset_index().to_csv(sm.output.layer, sep="\t", index=False, float_format="%.4g")
meta.to_csv(sm.output.variables, sep="\t", index=False, float_format="%.4g")
with pd.option_context("display.width", 200, "display.max_columns", 20):
    print(meta.drop(columns=["label", "source", "note", "domain"]).to_string(index=False), file=sys.stderr)
