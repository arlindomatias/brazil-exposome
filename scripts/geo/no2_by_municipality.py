"""Annual surface NO2 per municipality from the Anenberg et al. 1 km global GeoTIFFs (Snakemake script).

Inputs: one GeoTIFF per year (config `no2`; BigTIFF, float32 ppb, 256 x 256 deflate tiles, pixel-is-area grid from
ModelTiepoint / ModelPixelScale; nodata GDAL_NODATA -999 and NaN). Only the tiles that cover the bounding box of the
IBGE mesh are read and decoded (the global grid is 16,200 x 43,080 cells). For each municipality (outer rings,
scripts/geo/mesh.py) the cells whose centre falls inside the polygon are found once (matplotlib Path, bounding-box
subgrid) and the unweighted mean of the valid cells is taken for every year (cells ~0.9 km). A municipality without
a valid cell centre inside takes the nearest valid cell to its centroid (data/municipality_coordinates.tsv): column
`method`. Checks: same grid in every file; logged share of invalid cells in the window.

Output data/municipality_no2.tsv: mun, year, no2 (ppb), cells, method.
"""
import sys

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
years = [int(y) for y in sm.params.years]
allpts = np.vstack([r for rs in shapes for r in rs])
pad = 0.05


def read_window(path):
    """Brazil window of one GeoTIFF: decode only the tiles that intersect it."""
    with tifffile.TiffFile(path) as t:
        pg = t.pages[0]
        sx, sy, _ = pg.tags["ModelPixelScaleTag"].value
        _, _, _, x0, y0, _ = pg.tags["ModelTiepointTag"].value
        nodata = float(pg.tags["GDAL_NODATA"].value)
        H, W = pg.shape
        i0 = max(0, int(np.floor((y0 - (allpts[:, 1].max() + pad)) / sy)))
        i1 = min(H, int(np.ceil((y0 - (allpts[:, 1].min() - pad)) / sy)))
        j0 = max(0, int(np.floor((allpts[:, 0].min() - pad - x0) / sx)))
        j1 = min(W, int(np.ceil((allpts[:, 0].max() + pad - x0) / sx)))
        th, tw = pg.tilelength, pg.tilewidth
        across = -(-W // tw)
        out = np.full((i1 - i0, j1 - j0), np.nan, dtype=np.float32)
        fh = t.filehandle
        for ti in range(i0 // th, (i1 - 1) // th + 1):
            for tj in range(j0 // tw, (j1 - 1) // tw + 1):
                k = ti * across + tj
                fh.seek(pg.dataoffsets[k])
                seg = pg.decode(fh.read(pg.databytecounts[k]), k)[0].reshape(th, tw)
                r0, c0 = ti * th, tj * tw
                a, b = max(r0, i0), min(r0 + th, i1)
                c, d = max(c0, j0), min(c0 + tw, j1)
                out[a - i0:b - i0, c - j0:d - j0] = seg[a - r0:b - r0, c - c0:d - c0]
    out[out == nodata] = np.nan
    lat = y0 - (np.arange(i0, i1) + 0.5) * sy          # decreasing
    lon = x0 + (np.arange(j0, j1) + 0.5) * sx
    return out, lat, lon, (sx, sy, x0, y0, i0, j0)


grids, ref = [], None
for path, y in zip(sm.input.grids, years):
    g, lat, lon, geo = read_window(path)
    if ref is None:
        ref, LAT, LON = geo, lat, lon
    elif geo != ref:
        raise ValueError(f"{path}: grid differs from the first file")
    print(f"{y}: window {g.shape}, invalid {np.isnan(g).mean():.3f}, valid median {np.nanmedian(g):.2f} ppb",
          file=sys.stderr)
    grids.append(g)
G = np.stack(grids)                                     # years x lat x lon
valid = np.isfinite(G).any(axis=0)
VI, VJ = np.nonzero(valid)
sx, sy, x0, y0, i0, j0 = ref

rows, nearest = [], 0
for code, rs in zip(codes, shapes):
    vals = []
    for r in rs:
        a = max(0, int(np.floor((y0 - r[:, 1].max()) / sy - 0.5)) - i0)
        b = min(len(LAT), int(np.ceil((y0 - r[:, 1].min()) / sy - 0.5)) - i0 + 1)
        c = max(0, int(np.floor((r[:, 0].min() - x0) / sx - 0.5)) - j0)
        d = min(len(LON), int(np.ceil((r[:, 0].max() - x0) / sx - 0.5)) - j0 + 1)
        if a >= b or c >= d:
            continue
        LA, LO = np.meshgrid(LAT[a:b], LON[c:d], indexing="ij")
        inside = Path(r).contains_points(np.column_stack([LO.ravel(), LA.ravel()])).reshape(LA.shape)
        m = inside & valid[a:b, c:d]
        if m.any():
            vals.append(G[:, a:b, c:d][:, m])
    if vals:
        v, method = np.concatenate(vals, axis=1), "cells_inside"
    else:
        la, lo = coords.loc[code, "lat"], coords.loc[code, "lon"]
        k = np.argmin((LAT[VI] - la) ** 2 + ((LON[VJ] - lo) * np.cos(np.radians(la))) ** 2)
        v, method, nearest = G[:, VI[k], VJ[k]][:, None], "nearest_cell", nearest + 1
    for t, y in enumerate(years):
        ok = np.isfinite(v[t])
        rows.append(dict(mun=code, year=y, no2=float(v[t][ok].mean()) if ok.any() else np.nan, cells=int(ok.sum()),
                         method=method))

out = pd.DataFrame(rows)
out.to_csv(sm.output[0], sep="\t", index=False, float_format="%.4f")
print(f"{out['mun'].nunique()} municipalities ({nearest} from the nearest cell); missing {out['no2'].isna().sum()}; "
      f"median by year {out.groupby('year')['no2'].median().round(2).to_dict()}", file=sys.stderr)
