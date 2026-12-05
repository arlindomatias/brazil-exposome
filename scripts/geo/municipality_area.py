"""Official territorial area of each municipality (Snakemake script).

Reads the IBGE mesh metadata (cache/ibge_municipality_area.json: one record per municipality with `area.dimensao` in
km²) and writes data/municipality_area.tsv: mun (6 digits), area_km2 (official), area_mesh_km2 (area of the simplified
`minima` mesh, data/municipality_coordinates.tsv) and mesh_ratio. Every per-area variable of the atlas divides by the
official area: the simplified mesh shrinks some small municipalities (e.g. 355280 0.6 km² vs 20.4 official). Fails
unless the codes equal the mesh codes.
"""
import json
import sys

import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
meta = json.load(open(sm.input.metadata))
rows = []
for r in meta:
    if r["area"]["unidade"]["id"] != "km2":
        raise ValueError(f"{r['id']}: unexpected unit {r['area']['unidade']}")
    rows.append(dict(mun=r["id"][:6], area_km2=float(r["area"]["dimensao"])))
area = pd.DataFrame(rows).set_index("mun").sort_index()
if area.index.duplicated().any():
    raise ValueError("duplicated municipality codes in the IBGE metadata")
mesh = pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str}).set_index("mun")["area_km2"]
if set(area.index) != set(mesh.index):
    raise ValueError(f"codes differ from the mesh: {sorted(set(area.index) ^ set(mesh.index))[:10]}")
area["area_mesh_km2"] = mesh.reindex(area.index).round(3)
area["mesh_ratio"] = (area["area_mesh_km2"] / area["area_km2"]).round(4)
area.reset_index().to_csv(sm.output[0], sep="\t", index=False)
r = area["mesh_ratio"]
print(f"{len(area)} municipalities; Brazil official {area['area_km2'].sum():,.0f} km², mesh "
      f"{area['area_mesh_km2'].sum():,.0f} km²; mesh/official median {r.median():.3f}, P1 {r.quantile(.01):.3f}, "
      f"P99 {r.quantile(.99):.3f}; off by > 20%: {int(((r < 0.8) | (r > 1.25)).sum())}", file=sys.stderr)
print(area.sort_values("mesh_ratio").head(10).to_string(), file=sys.stderr)
