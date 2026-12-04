"""Recent climate per municipality: stations interpolated to the municipality centroids (Snakemake script).

Inputs: results/climate_stations_recent.tsv (annual mean per INMET automatic station),
data/municipality_coordinates.tsv (centroids), data/municipality_deaths_pop_age.tsv (population, for the
national mean).

1. Spatial quality control (config `climate.stations.qc`): for the listed variables, each station is compared
   with the inverse-distance-weighted value of its neighbours (leave-one-out); stations whose residual is more
   than `max_z` robust standard deviations (MAD x 1.4826) from the median residual are excluded (faulty sensors;
   smooth fields such as solar radiation). Not applied to temperature or rainfall, where large local
   differences are real (altitude, orographic rain).
2. Interpolation (config `climate.stations.idw`): value at each centroid = inverse-distance-weighted mean
   (weight 1 / distance^power, great-circle distance) of the `neighbours` nearest stations; a station closer
   than 1 km gives its own value. No altitude correction: mountain stations raise or lower their surroundings
   (temperature), and municipalities far from any station get a smooth regional value.
3. Brazil = mean of the municipalities weighted by their population in the last population year available.

Outputs: results/climate_municipality.tsv (mun, uf, variable, unit, value, nearest_station_km),
results/climate_stations_qc.tsv (station, variable, value, neighbours' value, z, excluded),
results/climate_municipality_summary.tsv (variable, unit, stations used and excluded, Brazil, municipal
range, median distance to the nearest station).
"""
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config["climate"]["stations"]
variables = cfg["variables"]
K, POWER = int(cfg["idw"]["neighbours"]), float(cfg["idw"]["power"])
QC_VARS, MAX_Z = set(cfg["qc"]["variables"]), float(cfg["qc"]["max_z"])

st = pd.read_csv(sm.input.stations, sep="\t", dtype={"station": str})
mun = pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str, "uf": str})
pop = pd.read_csv(sm.input.population, sep="\t", dtype={"mun": str})
pop_year = int(pop["year"].max())
pop = pop[pop["year"] == pop_year].groupby("mun")["population"].sum()


def distance(lat1, lon1, lat2, lon2):
    """Great-circle distance in km (matrix: points 1 in rows, points 2 in columns)."""
    la1, lo1, la2, lo2 = (np.radians(np.asarray(a, dtype=float)) for a in (lat1, lon1, lat2, lon2))
    a = (np.sin((la2[None] - la1[:, None]) / 2) ** 2
         + np.cos(la1[:, None]) * np.cos(la2[None]) * np.sin((lo2[None] - lo1[:, None]) / 2) ** 2)
    return 6371 * 2 * np.arcsin(np.sqrt(a))


def idw(D, values):
    """IDW of the K nearest columns of D (rows = targets); exact value within 1 km."""
    idx = np.argsort(D, axis=1)[:, :K]
    d = np.take_along_axis(D, idx, axis=1)
    w = 1 / np.maximum(d, 1.0) ** POWER
    return (w * values[idx]).sum(axis=1) / w.sum(axis=1), d[:, 0]


out, qc, summ = [], [], []
for var, spec in variables.items():
    s = st[st["variable"] == var].reset_index(drop=True)
    D = distance(s["lat"], s["lon"], s["lat"], s["lon"])
    np.fill_diagonal(D, np.inf)
    pred, _ = idw(D, s["value"].to_numpy())
    r = s["value"].to_numpy() - pred
    mad = np.median(np.abs(r - np.median(r))) * 1.4826
    z = (r - np.median(r)) / mad
    excl = (np.abs(z) > MAX_Z) if var in QC_VARS else np.zeros(len(s), dtype=bool)
    qc.append(s[["station", "name", "uf", "variable", "value"]].assign(neighbours_value=pred, z=z, excluded=excl))
    keep = s[~excl]
    if excl.any():
        print(f"{var}: excluded {excl.sum()} stations: "
              + ", ".join(f"{a} {b} ({c}) {v:.1f} vs {p:.1f}" for a, b, c, v, p in
                          zip(s.loc[excl, "station"], s.loc[excl, "name"], s.loc[excl, "uf"],
                              s.loc[excl, "value"], pred[excl])), file=sys.stderr)
    val, near = idw(distance(mun["lat"], mun["lon"], keep["lat"], keep["lon"]), keep["value"].to_numpy())
    m = mun[["mun", "uf"]].assign(variable=var, unit=spec["unit"], value=val, nearest_station_km=near)
    out.append(m)
    w = m["mun"].map(pop)
    if w.isna().any():
        raise ValueError(f"{int(w.isna().sum())} municipalities without population")
    summ.append(dict(variable=var, label=spec["label"], unit=spec["unit"], years=f"{min(cfg['years'])}-{max(cfg['years'])}",
                     stations=len(keep), stations_excluded=int(excl.sum()), stations_states=keep["uf"].nunique(),
                     brazil=float(np.average(m["value"], weights=w)), population_year=pop_year,
                     municipal_min=m["value"].min(), municipal_max=m["value"].max(),
                     nearest_station_km_median=float(np.median(near)), nearest_station_km_max=float(near.max())))
    print(f"{var}: {len(keep)} stations; Brazil {summ[-1]['brazil']:.2f}; municipalities "
          f"{m['value'].min():.2f}-{m['value'].max():.2f}; nearest station median {np.median(near):.0f} km, "
          f"max {near.max():.0f} km", file=sys.stderr)

pd.concat(out).to_csv(sm.output.municipality, sep="\t", index=False, float_format="%.4f")
pd.concat(qc).to_csv(sm.output.qc, sep="\t", index=False, float_format="%.4f")
pd.DataFrame(summ).to_csv(sm.output.summary, sep="\t", index=False, float_format="%.4f")
