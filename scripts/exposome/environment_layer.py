"""Environment layer of the municipal exposome (Snakemake script).

Per municipality (6-digit IBGE code, current division from data/municipality_coordinates.tsv) and census year:
- PM2.5 (data/municipality_pm25.tsv, annual municipal means of the ACAG SatPM grids): mean of the years within
  +- config `pm25.window` of the census year;
- NO2 (data/municipality_no2.tsv, annual municipal means of the Anenberg et al. 1 km grids): mean of the years of
  config `no2.census_years` for each census year (2000; 2008-2012; 2018-2020, the last files available);
- fire hotspots (data/municipality_fire.tsv, INPE reference satellite): mean annual hotspots per 100 km2 (official
  IBGE area, data/municipality_area.tsv) over the years within +- config `fire.window` of the census year; a census
  year whose window has no data (2000: the reference series starts in 2003) is left empty;
- land cover (data/municipality_land_cover.tsv, MapBiomas, % of the mapped area per group): the census year itself;
  MapBiomas codes outside the IBGE mesh (lagoons 430000, 510183) are dropped.
A census year needs every year of its window (fails otherwise). Climate moved to the physical layer
(scripts/exposome/physical_layer.py, user decision 2026-12-05).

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

no2 = pd.read_csv(sm.input.no2, sep="\t", dtype={"mun": str})
for y in years:
    span = [int(v) for v in cfg["no2"]["census_years"][y]]
    if set(span) - set(no2["year"]):
        raise ValueError(f"NO2: years {sorted(set(span) - set(no2['year']))} missing for the census year {y}")
    m = no2[no2["year"].isin(span)].groupby("mun")["no2"].mean()
    layer.loc[pd.MultiIndex.from_product([m.index, [y]]), "no2"] = m.to_numpy()
    yrs = f"{span[0]}-{span[-1]}" if len(span) > 1 else str(span[0])
    note = f"Mean of {yrs}" + ("; no file after 2020" if y > span[-1] + 2 else "") + (
        "; the 2011 file has ~45% of the values >= 5 ppb rounded to whole numbers" if 2011 in span else "")
    meta.append(dict(variable="no2", domain="Air pollution", label="NO2 at the surface, annual mean (ppb)", year=y,
                     source="Anenberg et al. 2022, global surface NO2 1 km (figshare 12968114)", note=note))

fire = pd.read_csv(sm.input.fire, sep="\t", dtype={"mun": str})
area = pd.read_csv(sm.input.area, sep="\t", dtype={"mun": str}).set_index("mun")["area_km2"]
w = int(cfg["fire"]["window"])
for y in years:
    span = list(range(y - w, y + w + 1))
    have = set(fire["year"]) & set(span)
    if not have:
        print(f"fire: no data for the census year {y} (window {span[0]}-{span[-1]}); left empty", file=sys.stderr)
        note = f"No reference-satellite data for {span[0]}-{span[-1]} (series starts in {cfg['fire']['first_year']})"
    elif have != set(span):
        raise ValueError(f"fire: years {sorted(set(span) - have)} missing for the census year {y}")
    else:
        m = fire[fire["year"].isin(span)].groupby("mun")["hotspots"].mean()
        dens = 100 * m / area.reindex(m.index)
        layer.loc[pd.MultiIndex.from_product([dens.index, [y]]), "fire_hotspots"] = dens.to_numpy()
        note = f"Mean annual hotspots {span[0]}-{span[-1]} per 100 km² of official IBGE area"
    meta.append(dict(variable="fire_hotspots", domain="Air pollution", label="Fire hotspots per 100 km² per year",
                     year=y, source="INPE BDQueimadas, reference satellite (AQUA afternoon)", note=note))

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

meta = summarise(layer, pd.DataFrame(meta), years)
layer.reset_index().to_csv(sm.output.layer, sep="\t", index=False, float_format="%.4g")
meta.to_csv(sm.output.variables, sep="\t", index=False, float_format="%.4g")
with pd.option_context("display.width", 200, "display.max_columns", 20):
    print(meta.drop(columns=["label", "source", "note", "domain"]).to_string(index=False), file=sys.stderr)
