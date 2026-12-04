"""Mean latitude and longitude of each municipality: centroid of its IBGE boundary polygon (Snakemake script).

Reads the IBGE municipality mesh (GeoJSON, current boundaries, written by download_ibge_mesh.py) and writes
data/municipality_coordinates.tsv: mun (first 6 digits of the IBGE code, as CODMUNRES after 2005), uf (first
2 digits), lat, lon (decimal degrees, WGS84/SIRGAS 2000), area_km2, parts (number of polygons), centroid_inside (whether
the centroid falls inside the municipality; False for crescent-shaped or multi-part municipalities) and
source.

Centroid = area-weighted centroid of all outer rings (shoelace formula). Longitudes are scaled by
cos(latitude) before computing areas and centroids, so that east-west and north-south degrees count about
the same (local equal-area approximation; good enough at municipality scale); the area uses the same
approximation (1 degree = 111.195 km). The mesh is the coarse "minima" quality: areas are approximate. The centroid is the
geometric centre of the territory, not of the population: in large municipalities (mainly in the North)
it can be far from the town where most people live.
Fails if a municipality code is repeated or if the mesh does not have the expected number of municipalities.
"""
import sys

import numpy as np
import pandas as pd
from matplotlib.path import Path

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.scriptdir)
from mesh import load_mesh  # noqa: E402

codes, shapes, _ = load_mesh(sm.input.municipalities, sm.input.states)
expected = int(sm.params.expected)


def centroid(rings):
    """Area-weighted centroid (lat, lon) and area (km2) of a list of outer rings (arrays of lon, lat)."""
    lat0 = np.mean(np.concatenate([r[:, 1] for r in rings]))
    k = np.cos(np.radians(lat0))
    total_a, cx, cy = 0.0, 0.0, 0.0
    for r in rings:
        x, y = r[:, 0] * k, r[:, 1]
        x1, y1 = np.roll(x, -1), np.roll(y, -1)
        cross = x * y1 - x1 * y
        a = cross.sum() / 2
        if a == 0:
            continue
        cx += ((x + x1) * cross).sum() / 6
        cy += ((y + y1) * cross).sum() / 6
        total_a += a
    return cy / total_a, cx / total_a / k, abs(total_a) * 111.195 ** 2


rows = []
for code, rings in zip(codes, shapes):
    lat, lon, area = centroid(rings)
    inside = any(Path(r).contains_point((lon, lat)) for r in rings)
    rows.append(dict(mun=code, uf=code[:2], lat=lat, lon=lon, area_km2=area, parts=len(rings), centroid_inside=inside))
out = pd.DataFrame(rows).sort_values("mun")
out["source"] = "IBGE municipality mesh (API v3 malhas, current boundaries), polygon centroid"

if out["mun"].duplicated().any():
    raise ValueError("repeated municipality codes in the mesh")
if len(out) != expected:
    raise ValueError(f"{len(out)} municipalities in the mesh, expected {expected}")
if not (out["lat"].between(-34.5, 5.5).all() and out["lon"].between(-74.5, -28.5).all()):
    raise ValueError("centroid outside Brazil's bounding box")

out.to_csv(sm.output[0], sep="\t", index=False, float_format="%.5f")
print(f"{len(out)} municipalities; lat {out['lat'].min():.2f} to {out['lat'].max():.2f}, "
      f"lon {out['lon'].min():.2f} to {out['lon'].max():.2f}; centroid outside the polygon: "
      f"{int((~out['centroid_inside']).sum())} ({', '.join(out.loc[~out['centroid_inside'], 'mun'])})",
      file=sys.stderr)
