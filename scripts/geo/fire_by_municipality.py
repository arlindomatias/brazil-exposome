"""INPE fire hotspots per municipality and year (Snakemake script).

Inputs: one zip per year with the INPE BDQueimadas CSV of the reference satellite (columns lat, lon, data_pas, pais,
estado, municipio, bioma; no IBGE code), and the IBGE mesh (scripts/geo/mesh.py, outer rings). Each hotspot of
`pais` Brasil is placed in the municipality whose polygon contains it (matplotlib Path, bounding-box prefilter;
the first polygon wins where the simplified rings overlap). Hotspots inside no polygon (coast, borders of the
simplified mesh) are dropped and reported. Check: share of hotspots whose state (from the mesh) equals the INPE
`estado` (accents and case ignored).

Output data/municipality_fire.tsv: mun, year, hotspots (every municipality of the mesh, zeros included).
"""
import csv
import io
import sys
import unicodedata
import zipfile

import numpy as np
import pandas as pd
from matplotlib.path import Path

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.params.geo)
from mesh import load_mesh  # noqa: E402

codes, shapes, _ = load_mesh(sm.input.municipalities, sm.input.states)
uf = pd.read_csv(sm.input.uf_regions, sep="\t", dtype=str)


def norm(x):
    return unicodedata.normalize("NFKD", x).encode("ascii", "ignore").decode().upper().strip()


state_of = dict(zip(uf["uf"], uf["state"].map(norm)))
boxes = [(r[:, 0].min(), r[:, 0].max(), r[:, 1].min(), r[:, 1].max(), Path(r), i)
         for i, rs in enumerate(shapes) for r in rs]

rows = []
for y, path in zip(sm.params.years, sm.input.zips):
    z = zipfile.ZipFile(path)
    [member] = [n for n in z.namelist() if n.lower().endswith(".csv")]
    with z.open(member) as f:
        d = pd.DataFrame(list(csv.DictReader(io.TextIOWrapper(f, "utf-8"))))
    d = d[d["pais"].str.strip().str.upper() == "BRASIL"]
    lon = pd.to_numeric(d["lon"].str.strip()).to_numpy()
    lat = pd.to_numeric(d["lat"].str.strip()).to_numpy()
    owner = np.full(len(d), -1)
    for x0, x1, y0, y1, poly, i in boxes:
        cand = np.flatnonzero((owner < 0) & (lon >= x0) & (lon <= x1) & (lat >= y0) & (lat <= y1))
        if cand.size:
            inside = poly.contains_points(np.column_stack([lon[cand], lat[cand]]))
            owner[cand[inside]] = i
    ok = owner >= 0
    mun = np.array(codes)[owner[ok]]
    same_state = np.mean([state_of[m[:2]] == norm(e) for m, e in zip(mun, d["estado"].to_numpy()[ok])])
    counts = pd.Series(mun).value_counts()
    rows += [dict(mun=c, year=int(y), hotspots=int(counts.get(c, 0))) for c in codes]
    print(f"{y}: {len(d):,} hotspots in Brazil, {(~ok).sum():,} outside the mesh ({100 * (~ok).mean():.2f}%), "
          f"state equal to INPE's {100 * same_state:.2f}%", file=sys.stderr)
pd.DataFrame(rows).to_csv(sm.output[0], sep="\t", index=False)
