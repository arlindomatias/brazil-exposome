"""Annual climate per municipality from the BR-DWGD monthly grids (Snakemake script).

Source (config `climate`): Brazilian Daily Weather Gridded Data (Xavier et al.), v3.2.4, monthly NetCDF4 files at
0.1 degree, 1961-2025, read from the zip in $DATA/<dataset>/ (h5py; int16/uint8 with scale_factor, add_offset and
_FillValue). Months are numbered from January 1961 (one time step per month, checked).

Zonal mean, area-weighted (scripts/climate/zonal.py): each 0.1-degree cell is split into `subdivide` x `subdivide`
sub-points; the weight of a cell in a municipality is the number of its sub-points inside the municipality polygon
(outer rings of the IBGE mesh, scripts/geo/mesh.py). Cells without data (sea, outside Brazil) are dropped and the
weights renormalised. A municipality with no sub-point on a valid cell takes the nearest valid cell to its centroid
(column `method`).

Annual value per calendar year (params `years`), by the variable's `stat`:
- mean (default): day-weighted mean of the monthly means;
- total: sum of the monthly totals divided by the days in the year (mm per day);
- range: highest minus lowest monthly mean of the year (annual temperature range);
- months_below: number of months whose value (monthly total for rainfall) is below `threshold` (dry months).
A variable with several `files` is the month-by-month mean of them (mean temperature = (Tmax + Tmin) / 2).

Output data/municipality_climate.tsv: mun, year, one column per variable, cells (cells with weight), method.
"""
import calendar
import io
import sys
import zipfile

import h5py
import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.params.geo)
from mesh import load_mesh  # noqa: E402

sys.path.insert(0, sm.scriptdir)
from zonal import municipality_weights  # noqa: E402

cfg = sm.config["climate"]
years = [int(y) for y in sm.params.years]
sub = int(cfg["subdivide"])
codes, shapes, _ = load_mesh(sm.input.municipalities, sm.input.states)
coords = pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str}).set_index("mun")

z = zipfile.ZipFile(sm.input.grids)
members = {n.split("_")[0]: n for n in z.namelist() if n.endswith(".nc")}
lat = lon = None


def read_months(var):
    """Monthly grids of the requested years: array (year, month, lat, lon), float32, NaN where no data."""
    global lat, lon
    with h5py.File(io.BytesIO(z.read(members[var])), "r") as f:
        la, lo = f["latitude"][:].astype(float), f["longitude"][:].astype(float)
        if lat is None:
            lat, lon = la, lo
        elif not (np.allclose(la, lat) and np.allclose(lo, lon)):
            raise ValueError(f"{var}: grid differs from the first variable")
        n = f["time"].shape[0]
        first_year = 1961
        if n % 12:
            raise ValueError(f"{var}: {n} time steps is not a whole number of years")
        days = np.diff(np.concatenate([[0.0], f["time"][:]])) / 24  # hours since 1961-01-01, one step per month
        d = f[var]
        scale = float(d.attrs.get("scale_factor", [1.0])[0])
        offset = float(d.attrs.get("add_offset", [0.0])[0])
        fill = d.attrs["_FillValue"][0]
        out = []
        for y in years:
            k = (y - first_year) * 12
            if k < 0 or k + 12 > n:
                raise ValueError(f"{var}: year {y} outside the file (1961-{first_year + n // 12 - 1})")
            expected = [calendar.monthrange(y, m)[1] for m in range(1, 13)]
            if y > first_year and not np.allclose(days[k:k + 12], expected):
                raise ValueError(f"{var} {y}: time steps are not the calendar months")
            raw = d[k:k + 12]
            g = raw.astype(np.float32) * scale + offset
            g[raw == fill] = np.nan
            out.append(g)
    return np.stack(out)


# annual values per variable: (year, lat, lon)
annual = {}
for name, v in cfg["variables"].items():
    m = np.mean([read_months(f) for f in v["files"]], axis=0)  # (year, month, lat, lon)
    dim = np.array([[calendar.monthrange(y, mo)[1] for mo in range(1, 13)] for y in years], dtype=np.float32)
    w = dim[:, :, None, None]
    stat = v.get("stat", "mean")
    if stat == "total":
        annual[name] = m.sum(axis=1) / dim.sum(axis=1)[:, None, None]
    elif stat == "mean":
        annual[name] = (m * w).sum(axis=1) / w.sum(axis=1)
    elif stat == "range":
        annual[name] = m.max(axis=1) - m.min(axis=1)
    elif stat == "months_below":
        below = (m < float(v["threshold"])).sum(axis=1).astype(np.float32)
        below[~np.isfinite(m).all(axis=1)] = np.nan
        annual[name] = below
    else:
        raise ValueError(f"{name}: unknown stat {stat}")
    print(f"{name}: annual grids {annual[name].shape}, valid cells {np.isfinite(annual[name][0]).mean():.3f}",
          file=sys.stderr)
valid = np.all([np.isfinite(a).all(axis=0) for a in annual.values()], axis=0)
rows = []
for code, ii, jj, wt, method in municipality_weights(codes, shapes, lat, lon, valid, sub, coords):
    vals = {name: (a[:, ii, jj] * wt).sum(axis=1) for name, a in annual.items()}
    for t, y in enumerate(years):
        rows.append(dict(mun=code, year=y, **{name: float(v[t]) for name, v in vals.items()}, cells=len(wt),
                         method=method))
nearest = sum(r["method"] == "nearest_cell" for r in rows) // len(years)

out = pd.DataFrame(rows)
if out[list(annual)].isna().any().any():
    raise ValueError("municipalities without climate values")
out.to_csv(sm.output[0], sep="\t", index=False, float_format="%.4f")
print(f"{out['mun'].nunique()} municipalities, years {years[0]}-{years[-1]}; nearest cell for {nearest}; "
      f"cells per municipality median {out.drop_duplicates('mun')['cells'].median():.0f}", file=sys.stderr)
for name in annual:
    s = out.groupby("year")[name].median()
    print(f"{name}: municipal median by year {s.round(2).to_dict()}", file=sys.stderr)
