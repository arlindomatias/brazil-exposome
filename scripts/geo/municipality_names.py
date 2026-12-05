"""Name, state and region of each municipality (Snakemake script).

Reads the IBGE localities API response (cache/ibge_municipality_names.json: id = 7-digit code, nome) and
data/uf_regions.tsv, and writes data/municipality_names.tsv: mun (6 digits), municipality, uf (abbreviation), state,
region, one row per municipality of the mesh (codes from data/municipality_area.tsv). API codes outside the mesh are
dropped and logged (e.g. 510183 Boa Esperança do Norte, installed after the mesh); fails if a mesh code has no name.
"""
import json
import sys

import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
api = pd.DataFrame([{"mun": str(r["id"])[:6], "municipality": r["nome"]} for r in json.load(open(sm.input.names))])
if api["mun"].duplicated().any():
    raise ValueError("duplicated codes in the IBGE localities response")
mesh = pd.read_csv(sm.input.area, sep="\t", dtype={"mun": str})["mun"]
extra = api[~api["mun"].isin(mesh)]
missing = sorted(set(mesh) - set(api["mun"]))
if missing:
    raise ValueError(f"mesh municipalities without a name: {missing[:10]}")
uf = pd.read_csv(sm.input.uf_regions, sep="\t", dtype={"uf": str}).set_index("uf")
out = api[api["mun"].isin(mesh)].sort_values("mun").reset_index(drop=True)
out["uf"] = out["mun"].str[:2].map(uf["abbreviation"])
out["state"] = out["mun"].str[:2].map(uf["state"])
out["region"] = out["mun"].str[:2].map(uf["region"])
if out[["uf", "state", "region"]].isna().any().any():
    raise ValueError("state code without a row in data/uf_regions.tsv")
out.to_csv(sm.output[0], sep="\t", index=False)
print(f"{len(out)} municipalities named; dropped (not in the mesh): {extra.to_dict('records')}", file=sys.stderr)
