"""Health-care supply counts per municipality from the DATASUS CNES files (Snakemake script).

Inputs: one .dbc per type x state for the July competence of each year (config `health_supply`), read with
pyreaddbc (dbc -> dbf) and a fixed-width numpy dBase reader restricted to the needed columns. Municipality = first
6 digits of CODUFMUN (where the establishment is located); the CNES codes of the Federal District administrative
regions (53xxxx) are merged into Brasília (530010), the only DF municipality of the IBGE mesh. Checks: COMPETEN equals the expected competence.

Counts (config `health_supply`):
- LT: hospital_beds / hospital_beds_sus (QT_EXIST / QT_SUS, every TP_LEITO except complementary), icu_beds /
  icu_beds_sus (CODLEITO in `beds.icu_codes`);
- PF: doctors, nurses = distinct professionals (CPF_PROF, CNS_PROF when blank) per municipality by CBO prefix
  (a professional working in two municipalities counts in both);
- EP: esf_teams = distinct IDEQUIPE of the `esf.types` active in the month (DT_ATIVA <= competence < DT_DESAT;
  DT_DESAT 900001 = active);
- EQ: existing units (QT_EXIST) per `equipment` group;
- HB: oncology_centres = distinct establishments with a habilitation in `oncology_habilitations` valid in the month
  (CMPT_INI <= competence <= CMPT_FIM).
Personal columns of PF (names, registration numbers) are never written: only counts.

Output data/municipality_health_supply_counts.tsv: mun, year, variable, count (municipalities with any record).
"""
import os
import struct
import sys
import tempfile
from collections import Counter

import numpy as np
import pandas as pd
from pyreaddbc import dbc2dbf

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config["health_supply"]
month = int(cfg["month"])


def read_dbc(path, columns):
    """Selected text columns of a .dbc file (fixed-width dBase records, deleted records dropped)."""
    with tempfile.TemporaryDirectory() as tmp:
        dbf = os.path.join(tmp, "x.dbf")
        dbc2dbf(path, dbf)
        raw = open(dbf, "rb").read()
    n_rows, header_len, record_len = struct.unpack("<IHH", raw[4:12])
    fields, pos, start = {}, 32, 1
    while raw[pos] != 0x0D:
        name = raw[pos:pos + 11].split(b"\0")[0].decode().upper()
        fields[name] = (start, raw[pos + 16])
        start += raw[pos + 16]
        pos += 32
    missing = [c for c in columns if c not in fields]
    if missing:
        raise ValueError(f"{path}: columns {missing} not in the file")
    rec = np.frombuffer(raw, dtype=np.uint8, count=n_rows * record_len, offset=header_len).reshape(n_rows, record_len)
    rec = rec[rec[:, 0] != ord("*")]
    out = {}
    for c in columns:
        s, length = fields[c]
        col = np.ascontiguousarray(rec[:, s:s + length]).view(f"S{length}").ravel()
        out[c] = pd.Series(col).str.decode("latin-1").str.strip()
    return pd.DataFrame(out)


def municipality(codufmun):
    m = codufmun.str[:6]
    return m.where(~m.str.startswith("53"), "530010")


def files(t, year):
    yymm = f"{year % 100:02d}{month:02d}"
    return [os.path.join(sm.params.cnes_dir, t, f"{t}{uf}{yymm}.dbc") for uf in sm.params.ufs]


def num(s):
    return pd.to_numeric(s, errors="coerce").fillna(0)


rows = []


def add(series, year, variable):
    for mun, v in series.items():
        rows.append(dict(mun=mun, year=year, variable=variable, count=float(v)))
    print(f"{year} {variable}: Brazil {series.sum():,.0f}, municipalities with > 0: {(series > 0).sum()}",
          file=sys.stderr)


def check_competence(df, comp, path):
    bad = df["COMPETEN"] != str(comp)
    if bad.any():
        raise ValueError(f"{path}: COMPETEN {df.loc[bad, 'COMPETEN'].unique()[:3]} != {comp}")


icu = {int(c) for c in cfg["beds"]["icu_codes"]}
onco = {int(c) for c in cfg["oncology_habilitations"]}
esf = set(cfg["esf"]["types"])
prof = cfg["professionals"]

for year in [int(y) for y in sm.params.years]:
    comp = year * 100 + month

    # LT: beds
    lt = []
    for p in files("LT", year):
        d = read_dbc(p, ["CODUFMUN", "TP_LEITO", "CODLEITO", "QT_EXIST", "QT_SUS", "COMPETEN"])
        check_competence(d, comp, p)
        lt.append(d)
    lt = pd.concat(lt)
    lt["mun"] = municipality(lt["CODUFMUN"])
    lt["exist"], lt["sus"], lt["code"] = num(lt["QT_EXIST"]), num(lt["QT_SUS"]), num(lt["CODLEITO"]).astype(int)
    comp_beds = lt[lt["TP_LEITO"] == cfg["beds"]["complementary_type"]]
    print(f"{year} complementary bed codes (existing): "
          f"{comp_beds.groupby('code')['exist'].sum().astype(int).to_dict()}", file=sys.stderr)
    hosp = lt[lt["TP_LEITO"] != cfg["beds"]["complementary_type"]]
    add(hosp.groupby("mun")["exist"].sum(), year, "hospital_beds")
    add(hosp.groupby("mun")["sus"].sum(), year, "hospital_beds_sus")
    u = lt[lt["code"].isin(icu)]
    add(u.groupby("mun")["exist"].sum(), year, "icu_beds")
    add(u.groupby("mun")["sus"].sum(), year, "icu_beds_sus")

    # PF: professionals (distinct per municipality)
    seen = {k: set() for k in prof}
    for p in files("PF", year):
        d = read_dbc(p, ["CODUFMUN", "CPF_PROF", "CNS_PROF", "CBO", "COMPETEN"])
        check_competence(d, comp, p)
        pid = d["CPF_PROF"].where(d["CPF_PROF"] != "", "CNS" + d["CNS_PROF"])
        for k, prefixes in prof.items():
            m = d["CBO"].str.startswith(tuple(prefixes))
            seen[k].update(zip(municipality(d.loc[m, "CODUFMUN"]), pid[m]))
    for k, pairs in seen.items():
        add(pd.Series(Counter(m for m, _ in pairs)).sort_index(), year, k)

    # EP: Family Health Strategy teams active in the month
    ep = []
    for p in files("EP", year):
        d = read_dbc(p, ["CODUFMUN", "IDEQUIPE", "TIPO_EQP", "DT_ATIVA", "DT_DESAT", "COMPETEN"])
        check_competence(d, comp, p)
        ep.append(d)
    ep = pd.concat(ep)
    print(f"{year} team types: {ep['TIPO_EQP'].value_counts().sort_index().to_dict()}", file=sys.stderr)
    active = (num(ep["DT_ATIVA"]) <= comp) & ((ep["DT_DESAT"] == "") | (num(ep["DT_DESAT"]) > comp))
    t = ep[active & ep["TIPO_EQP"].isin(esf)]
    add(t.groupby(municipality(t["CODUFMUN"]))["IDEQUIPE"].nunique(), year, "esf_teams")

    # EQ: equipment
    eq = []
    for p in files("EQ", year):
        d = read_dbc(p, ["CODUFMUN", "TIPEQUIP", "CODEQUIP", "QT_EXIST", "COMPETEN"])
        check_competence(d, comp, p)
        eq.append(d)
    eq = pd.concat(eq)
    eq["tip"], eq["code"], eq["exist"] = num(eq["TIPEQUIP"]).astype(int), num(eq["CODEQUIP"]).astype(int), num(eq["QT_EXIST"])
    for name, g in cfg["equipment"].items():
        e = eq[(eq["tip"] == int(g["type"])) & eq["code"].isin([int(c) for c in g["codes"]])]
        add(e.groupby(municipality(e["CODUFMUN"]))["exist"].sum(), year, name)

    # HB: oncology centres
    hb = []
    for p in files("HB", year):
        d = read_dbc(p, ["CNES", "CODUFMUN", "SGRUPHAB", "CMPT_INI", "CMPT_FIM", "COMPETEN"])
        check_competence(d, comp, p)
        hb.append(d)
    hb = pd.concat(hb)
    valid = (num(hb["CMPT_INI"]) <= comp) & (num(hb["CMPT_FIM"]) >= comp) & num(hb["SGRUPHAB"]).astype(int).isin(onco)
    h = hb[valid]
    add(h.groupby(municipality(h["CODUFMUN"]))["CNES"].nunique(), year, "oncology_centres")

out = pd.DataFrame(rows)
out = out[out["count"] > 0].sort_values(["year", "variable", "mun"])
out.to_csv(sm.output[0], sep="\t", index=False, float_format="%.0f")
