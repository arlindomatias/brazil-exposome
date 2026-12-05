"""Confirmed pesticide poisonings per municipality of residence and year, from SINAN IEXO (Snakemake script).

Inputs: national IEXOBRyy.dbc files (params `years`), read with scripts/development/dbc_reader.py restricted to
ID_MN_RESI, AGENTE_TOX, CLASSI_FIN, NU_ANO (no personal column is read). Kept: CLASSI_FIN in config
`pesticide_poisoning.confirmed` (1 = confirmed intoxication). AGENTE_TOX zero-padded to 2 digits (a few 2010 records
have 1 digit). Municipality = ID_MN_RESI (6 digits); DF administrative regions (53xxxx) -> 530010; blank or codes
outside the mesh are dropped and reported. Year = year of the file (NU_ANO checked).

Output data/municipality_pesticide_poisoning.tsv: mun, year, variable (config `agents`), cases (non-zero only).
"""
import sys

import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, str(__import__("pathlib").Path(sm.input.reader).resolve().parent))
from dbc_reader import read_dbc  # noqa: E402

cfg = sm.config["pesticide_poisoning"]
muns = set(pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str})["mun"])
rows = []
for y, path in zip(sm.params.years, sm.input.files):
    d = read_dbc(path, ["ID_MN_RESI", "AGENTE_TOX", "CLASSI_FIN", "NU_ANO"])
    if not (d["NU_ANO"] == str(y)).all():
        raise ValueError(f"{path}: NU_ANO {d['NU_ANO'].value_counts().to_dict()}")
    agent = d["AGENTE_TOX"].where(d["AGENTE_TOX"] == "", d["AGENTE_TOX"].str.zfill(2))
    conf = d["CLASSI_FIN"].isin(cfg["confirmed"])
    mun = d["ID_MN_RESI"].str[:6]
    mun = mun.where(~mun.str.startswith("53"), "530010")
    inside = mun.isin(muns)
    msg = [f"{y}: {len(d):,} notifications, confirmed {conf.sum():,}; outside the mesh or blank {(~inside).sum():,}"]
    for name, a in cfg["agents"].items():
        sel = conf & inside & agent.isin(a["codes"])
        c = mun[sel].value_counts()
        rows += [dict(mun=m, year=int(y), variable=name, cases=int(n)) for m, n in c.items()]
        msg.append(f"{name} {sel.sum():,}")
    print("; ".join(msg), file=sys.stderr)
pd.DataFrame(rows).sort_values(["variable", "year", "mun"]).to_csv(sm.output[0], sep="\t", index=False)
