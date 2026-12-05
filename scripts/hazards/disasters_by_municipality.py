"""Disaster records and people displaced per municipality and year (Snakemake script).

Input: the consolidated CSV of the Atlas Digital de Desastres no Brasil (semicolon-separated, latin-1; one row per
disaster record). Municipality = first 6 digits of Cod_IBGE_Mun (codes outside the IBGE mesh are reported and
dropped); year = year of Data_Evento (DD/MM/YYYY). Counts per group of config `disasters.groups` (column, values)
and all records; displaced = sum of the `disasters.displaced` columns (non-numeric -> 0).

Output data/municipality_disasters.tsv: mun, year, variable (disasters_all, the groups, displaced), value; only
municipality x year x variable with a record (absent = 0).
"""
import sys

import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config["disasters"]
muns = set(pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str})["mun"])
d = pd.read_csv(sm.input.csv, sep=";", encoding="latin-1", dtype=str, low_memory=False)
d["mun"] = d["Cod_IBGE_Mun"].str.strip().str[:6]
d["year"] = pd.to_numeric(d["Data_Evento"].str.strip().str[-4:], errors="coerce")
bad = d["year"].isna() | ~d["mun"].isin(muns)
print(f"{len(d):,} records; dropped {bad.sum():,} (no event year {d['year'].isna().sum():,}, code outside the mesh "
      f"{(~d['mun'].isin(muns)).sum():,}: {sorted(set(d.loc[~d['mun'].isin(muns), 'mun']))[:10]})", file=sys.stderr)
d = d[~bad].copy()
d["year"] = d["year"].astype(int)
parts = [d.groupby(["mun", "year"]).size().rename("value").reset_index().assign(variable="disasters_all")]
for name, g in cfg["groups"].items():
    sel = d[d[g["column"]].isin(g["values"])]
    print(f"{name}: {len(sel):,} records", file=sys.stderr)
    parts.append(sel.groupby(["mun", "year"]).size().rename("value").reset_index().assign(variable=name))
disp = sum(pd.to_numeric(d[c].str.replace(",", ".", regex=False), errors="coerce").fillna(0) for c in cfg["displaced"])
parts.append(d.assign(value=disp).groupby(["mun", "year"])["value"].sum().reset_index().assign(variable="displaced"))
out = pd.concat(parts, ignore_index=True)
out = out[out["value"] > 0][["mun", "year", "variable", "value"]].sort_values(["variable", "year", "mun"])
out.to_csv(sm.output[0], sep="\t", index=False)
print(out.groupby(["variable"])["value"].sum().to_string(), file=sys.stderr)
