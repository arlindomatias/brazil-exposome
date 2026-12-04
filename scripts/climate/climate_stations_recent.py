"""Recent climate per INMET automatic station: mean of the last complete years (Snakemake script).

Inputs: the yearly INMET zips (one CSV of hourly records per station; header with UF, station name, code,
LATITUDE, LONGITUDE, ALTITUDE; decimal comma; missing = blank or -9999), read without extracting.
Config `climate.stations.variables`: for each variable the start of its column name, how hours are combined
into a day (`mean` or `sum`) and a scale factor (radiation kJ/m² -> MJ/m²).

Quality rules (config `climate.stations.quality`):
- day: `mean` variables need >= `min_hours_mean` valid hours; precipitation (`sum`, `full_day: true`) needs
  all 24 hours; radiation (`sum`, blank at night) needs >= `min_hours_radiation` valid hours and the air
  temperature present in all 24 hours (station running all day), negatives set to 0;
- month: >= `min_days_month` valid days; value = mean of the valid days;
- year: all 12 months valid; annual value = mean of the months weighted by their days (for `sum` variables
  this is the annual total / days, i.e. a mean per day);
- station: mean of its valid years, kept if it has >= `min_years`.
Stations are identified by their code (WMO code of the header); coordinates are taken from the last year.

Output: results/climate_stations_recent.tsv: station, name, uf, lat, lon, altitude, variable, unit, value,
n_years (valid years used).
"""
import io
import sys
import zipfile

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config["climate"]["stations"]
q = cfg["quality"]
variables = cfg["variables"]
DAYS = np.array([31, 28.25, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31])


def num(s):
    v = pd.to_numeric(s.astype(str).str.replace(",", ".", regex=False), errors="coerce")
    return v.where(v != -9999)


def read_station(raw):
    """Header (dict) and hourly table (date + one column per variable) of one station CSV."""
    lines = raw.decode("latin-1").splitlines()
    head = {}
    for l in lines[:8]:
        k, _, v = l.partition(":;")
        head[k.strip().upper()] = v.strip().rstrip(";")
    d = pd.read_csv(io.StringIO("\n".join(lines[8:])), sep=";", dtype=str)
    out = pd.DataFrame({"date": pd.to_datetime(d.iloc[:, 0], format="mixed")})
    for var, spec in variables.items():
        col = next((c for c in d.columns if c.upper().startswith(spec["column"])), None)
        if col is None:
            raise ValueError(f"column {spec['column']} missing in {head.get('ESTACAO')}")
        out[var] = num(d[col]) * float(spec.get("scale", 1))
    return head, out


def annual(h):
    """Annual value per variable for one station-year (NaN when the quality rules fail)."""
    h = h.copy()
    for var, spec in variables.items():
        if spec["stat"] == "sum" and not spec.get("full_day"):
            h[var] = h[var].clip(lower=0)  # radiation: small negative night readings
    g = h.groupby(h["date"].dt.normalize())
    temp_full = g["temperature"].count() >= 24
    res = {}
    for var, spec in variables.items():
        cnt = g[var].count()
        if spec["stat"] == "mean":
            dv = g[var].mean().where(cnt >= q["min_hours_mean"])
        elif spec.get("full_day"):
            dv = g[var].sum().where(cnt >= 24)
        else:  # radiation: blank at night
            dv = g[var].sum().where((cnt >= q["min_hours_radiation"]) & temp_full)
        dv = dv.dropna()
        m = dv.groupby(dv.index.month).agg(["mean", "size"])
        m = m[m["size"] >= q["min_days_month"]]["mean"]
        res[var] = float((m.reindex(range(1, 13)).to_numpy() * DAYS).sum() / DAYS.sum()) if len(m) == 12 else np.nan
    return res


rows, meta = [], {}
for year, path in zip(cfg["years"], sm.input.zips):
    with zipfile.ZipFile(path) as z:
        names = [n for n in z.namelist() if n.upper().endswith(".CSV")]
        for n in names:
            head, h = read_station(z.read(n))
            code = head["CODIGO (WMO)"]
            meta[code] = dict(name=head["ESTACAO"], uf=head["UF"], lat=float(head["LATITUDE"].replace(",", ".")),
                              lon=float(head["LONGITUDE"].replace(",", ".")),
                              altitude=float(head["ALTITUDE"].replace(",", ".")) if head.get("ALTITUDE") else np.nan)
            for var, v in annual(h).items():
                rows.append(dict(station=code, year=year, variable=var, value=v))
    print(f"{year}: {len(names)} station files", file=sys.stderr)

sy = pd.DataFrame(rows).dropna(subset=["value"])
st = (sy.groupby(["station", "variable"])["value"].agg(value="mean", n_years="size").reset_index())
st = st[st["n_years"] >= q["min_years"]]
m = pd.DataFrame.from_dict(meta, orient="index").rename_axis("station").reset_index()
st = m.merge(st, on="station")
st["unit"] = st["variable"].map({k: v["unit"] for k, v in variables.items()})
bad = st[~(st["lat"].between(-34.5, 5.5) & st["lon"].between(-74.5, -28.5))]
if len(bad):
    print(f"dropped {bad['station'].nunique()} stations with coordinates outside Brazil: "
          f"{sorted(bad['station'].unique())}", file=sys.stderr)
    st = st.drop(bad.index)
st = st[["station", "name", "uf", "lat", "lon", "altitude", "variable", "unit", "value", "n_years"]]
st.sort_values(["variable", "station"]).to_csv(sm.output[0], sep="\t", index=False, float_format="%.4f")
for var in variables:
    s = st[st["variable"] == var]
    print(f"{var}: {len(s)} stations (of {len(meta)}), {s['uf'].nunique()} states, "
          f"{s['value'].min():.2f}-{s['value'].max():.2f} {variables[var]['unit']}", file=sys.stderr)
