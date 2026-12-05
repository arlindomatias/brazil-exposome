"""Annual surface PM2.5 per municipality from the 0.01-degree satellite grids (Snakemake script).

For each municipality (IBGE mesh in cache/, outer rings) the grid cells whose centre falls inside the polygon are
found once (matplotlib Path, bounding-box subgrid) and their unweighted mean is taken for every year (cells are
~1.1 x 1.1 km, so equal-area weighting inside one municipality is a negligible error). Fill values (< 0) and NaN
are ignored. A municipality with no valid cell centre inside (small or island municipalities) takes the nearest
valid cell to its centroid (searched over the whole window) (data/municipality_coordinates.tsv): column `method` says which.

Output data/municipality_pm25.tsv: mun, year, pm25 (ug/m3), cells, method.
"""
import sys

import h5py
import numpy as np
import pandas as pd
from matplotlib.path import Path

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.params.geo)
from mesh import load_mesh  # noqa: E402

years = [int(y) for y in sm.params.years]  # one grid per year, same order as input.grids
codes, shapes, _ = load_mesh(sm.input.municipalities, sm.input.states)
coords = pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str}).set_index("mun")

allpts = np.vstack([r for rs in shapes for r in rs])
pad = 0.05
with h5py.File(sm.input.grids[0], "r") as f:
    lat, lon = f["lat"][:].astype(float), f["lon"][:].astype(float)
dlat, dlon = lat[1] - lat[0], lon[1] - lon[0]
i0 = max(0, int(np.searchsorted(lat, allpts[:, 1].min() - pad)))
i1 = min(len(lat), int(np.searchsorted(lat, allpts[:, 1].max() + pad)) + 1)
j0 = max(0, int(np.searchsorted(lon, allpts[:, 0].min() - pad)))
j1 = min(len(lon), int(np.searchsorted(lon, allpts[:, 0].max() + pad)) + 1)
lat, lon = lat[i0:i1], lon[j0:j1]
grids = []
for path, year in zip(sm.input.grids, years):
    with h5py.File(path, "r") as f:
        if not np.allclose(f["lat"][i0:i1], lat) or not np.allclose(f["lon"][j0:j1], lon):
            raise ValueError(f"{path}: grid differs from the first year")
        g = f["PM25"][i0:i1, j0:j1].astype(np.float32)
    g[~(g >= 0)] = np.nan
    grids.append(g)
    print(f"{year}: window {g.shape}, valid {np.isfinite(g).mean():.3f}", file=sys.stderr)
G = np.stack(grids)                                    # year x lat x lon
valid_any = np.isfinite(G).any(axis=0)
VALID = np.nonzero(valid_any)

rows = []
nearest = 0
for code, rs in zip(codes, shapes):
    idx = []
    for r in rs:
        a = int(np.searchsorted(lat, r[:, 1].min())); b = int(np.searchsorted(lat, r[:, 1].max(), side="right"))
        c = int(np.searchsorted(lon, r[:, 0].min())); d = int(np.searchsorted(lon, r[:, 0].max(), side="right"))
        if a >= b or c >= d:
            continue
        LA, LO = np.meshgrid(lat[a:b], lon[c:d], indexing="ij")
        inside = Path(r).contains_points(np.column_stack([LO.ravel(), LA.ravel()])).reshape(LA.shape)
        ii, jj = np.nonzero(inside & valid_any[a:b, c:d])
        idx.append(np.column_stack([ii + a, jj + c]))
    idx = np.vstack(idx) if idx else np.empty((0, 2), int)
    idx = np.unique(idx, axis=0)
    if len(idx):
        vals, method = G[:, idx[:, 0], idx[:, 1]], "cells_inside"
    else:
        la, lo = coords.loc[code, "lat"], coords.loc[code, "lon"]
        vi, vj = VALID
        k = np.argmin((lat[vi] - la) ** 2 + ((lon[vj] - lo) * np.cos(np.radians(la))) ** 2)
        vals = G[:, vi[k], vj[k]][:, None]
        method, nearest = "nearest_cell", nearest + 1
    for y, v in zip(years, vals):
        rows.append(dict(mun=code, year=y, pm25=float(np.nanmean(v)), cells=int(np.isfinite(v).sum()), method=method))

out = pd.DataFrame(rows)
if out["pm25"].isna().any():
    raise ValueError("municipalities without PM2.5: " + ", ".join(out.loc[out["pm25"].isna(), "mun"].unique()))
out.to_csv(sm.output[0], sep="\t", index=False, float_format="%.4g")
m = out.groupby("mun")["pm25"].mean()
print(f"{out['mun'].nunique()} municipalities ({nearest} from the nearest cell); mean of {years[0]}-{years[-1]}: "
      f"median {m.median():.2f}, P5 {m.quantile(0.05):.2f}, P95 {m.quantile(0.95):.2f}, max {m.max():.2f} ug/m3",
      file=sys.stderr)
