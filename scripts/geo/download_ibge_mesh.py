"""Download IBGE boundary meshes (GeoJSON) from the IBGE localities/mesh API (Snakemake script).

Config `map.mesh`: url template and quality. Writes the municipality mesh (one feature per municipality,
property `codarea` = 7-digit IBGE code) and the state mesh, and logs the download date, size and the
number of features.
"""
import datetime
import json
import sys
import urllib.request

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config["map"]["mesh"]

for level, out in [("municipio", sm.output.municipalities), ("UF", sm.output.states)]:
    url = cfg["url"].format(level=level, quality=cfg["quality"])
    with urllib.request.urlopen(url, timeout=120) as resp:
        raw = resp.read()
    features = json.loads(raw)["features"]
    with open(out, "wb") as fh:
        fh.write(raw)
    print(f"{datetime.date.today()} {url}: {len(raw):,} bytes, {len(features)} features", file=sys.stderr)
