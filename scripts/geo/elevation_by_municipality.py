"""Altitude per municipality from the WorldClim 2.1 30-arc-second elevation grid (Snakemake script).

Input: zip with one global GeoTIFF (int16 metres, deflate, GDAL_NODATA; pixel-is-area grid given by the GeoTIFF
ModelTiepoint / ModelPixelScale tags), read with tifffile and cropped to the bounding box of the IBGE mesh.
For each municipality (outer rings, scripts/geo/mesh.py) the cells whose centre falls inside the polygon are found
(matplotlib Path, bounding-box subgrid); their unweighted mean, SD, minimum and maximum are taken (cells ~0.9 km, so
equal weights inside one municipality are a negligible error). A municipality with no valid cell centre inside takes
the nearest valid cell to its centroid (data/municipality_coordinates.tsv): column `method`.

Output data/municipality_elevation.tsv: mun, altitude_mean, altitude_sd, altitude_min, altitude_max (m), cells, method.
"""
import sys
import zipfile

import numpy as np
import pandas as pd
import tifffile
from matplotlib.path import Path

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.params.geo)
from mesh import load_mesh  # noqa: E402

codes, shapes, _ = load_mesh(sm.input.municipalities, sm.input.states)
coords = pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str}).set_index("mun")

z = zipfile.ZipFile(sm.input.grid)
[member] = [n for n in z.namelist() if n.lower().endswith(".tif")]
with z.open(member) as f, tifffile.TiffFile(f) as t:
    page = t.pages[0]
    sx, sy, _ = page.tags["ModelPixelScaleTag"].value
    _, _, _, x0, y0, _ = page.tags["ModelTiepointTag"].value
    nodata = int(float(page.tags["GDAL_NODATA"].value))
    full = page.asarray()
print(f"grid {full.shape}, pixel {sx:.6f} x {sy:.6f} deg, origin ({x0}, {y0}), nodata {nodata}", file=sys.stderr)

allpts = np.vstack([r for rs in shapes for r in rs])
pad = 0.05
i0 = max(0, int(np.floor((y0 - (allpts[:, 1].max() + pad)) / sy)))
i1 = min(full.shape[0], int(np.ceil((y0 - (allpts[:, 1].min() - pad)) / sy)))
j0 = max(0, int(np.floor((allpts[:, 0].min() - pad - x0) / sx)))
j1 = min(full.shape[1], int(np.ceil((allpts[:, 0].max() + pad - x0) / sx)))
G = full[i0:i1, j0:j1].astype(np.float32)
del full
G[G == nodata] = np.nan
lat = y0 - (np.arange(i0, i1) + 0.5) * sy          # decreasing
lon = x0 + (np.arange(j0, j1) + 0.5) * sx          # increasing
valid = np.isfinite(G)
VI, VJ = np.nonzero(valid)
print(f"Brazil window {G.shape}, valid {valid.mean():.3f}", file=sys.stderr)

rows, nearest = [], 0
for code, rs in zip(codes, shapes):
    vals = []
    for r in rs:
        # rows: lat decreasing, so the polygon's max latitude gives the first row
        a = max(0, int(np.floor((y0 - r[:, 1].max()) / sy - 0.5)) - i0)
        b = min(len(lat), int(np.ceil((y0 - r[:, 1].min()) / sy - 0.5)) - i0 + 1)
        c = max(0, int(np.floor((r[:, 0].min() - x0) / sx - 0.5)) - j0)
        d = min(len(lon), int(np.ceil((r[:, 0].max() - x0) / sx - 0.5)) - j0 + 1)
        if a >= b or c >= d:
            continue
        LA, LO = np.meshgrid(lat[a:b], lon[c:d], indexing="ij")
        inside = Path(r).contains_points(np.column_stack([LO.ravel(), LA.ravel()])).reshape(LA.shape)
        v = G[a:b, c:d][inside & valid[a:b, c:d]]
        if v.size:
            vals.append(v)
    if vals:
        v, method = np.concatenate(vals), "cells_inside"
    else:
        la, lo = coords.loc[code, "lat"], coords.loc[code, "lon"]
        k = np.argmin((lat[VI] - la) ** 2 + ((lon[VJ] - lo) * np.cos(np.radians(la))) ** 2)
        v, method, nearest = np.array([G[VI[k], VJ[k]]]), "nearest_cell", nearest + 1
    rows.append(dict(mun=code, altitude_mean=float(v.mean()), altitude_sd=float(v.std()) if v.size > 1 else np.nan,
                     altitude_min=float(v.min()), altitude_max=float(v.max()), cells=int(v.size), method=method))

out = pd.DataFrame(rows)
out.to_csv(sm.output[0], sep="\t", index=False, float_format="%.1f")
print(f"{len(out)} municipalities ({nearest} from the nearest cell); cells per municipality median "
      f"{out['cells'].median():.0f}; altitude_mean median {out['altitude_mean'].median():.0f} m, P5 "
      f"{out['altitude_mean'].quantile(0.05):.0f}, P95 {out['altitude_mean'].quantile(0.95):.0f}, max "
      f"{out['altitude_mean'].max():.0f} ({out.loc[out['altitude_mean'].idxmax(), 'mun']})", file=sys.stderr)
