"""SUS admissions of one competence year for the outcome series, two tables (Snakemake script).

Same records and coding as scripts/hospital/sih_admissions_year.py (AIH type 1, ANO_CMPT, MUNIC_RES, SEXO 1 / 2-3,
COD_IDADE + IDADE); personal fields are never read. Read here because the per-year admission tables keep only the
3-character main diagnosis and 5-year age groups up to 80+:

1. any mention (outcomes of config `outcomes.definitions` with `source: any_mention`): admissions with one of the `any`
   code prefixes in the main diagnosis or a secondary diagnosis, none of `exclude_any` anywhere (as the multiple causes
   of the death certificate). Secondary diagnoses: DIAG_SECUN ("0000" = none) and DIAGSEC1-DIAGSEC9 when the file has
   them (fields filled from 2015; until 2014 only DIAG_SECUN): the number of recorded diagnoses changes in 2015, so
   any-mention counts have a break there. By municipality x sex x age group of `population.age_groups` (80+ open);
   `underlying` = the code is the main diagnosis (the counterpart of the underlying cause of death).
2. state x sex x 5-year age group up to `outcomes.apc.age_groups.top` (90+) for every outcome (underlying = main
   diagnosis `codes`, or any mention) and every reference series of `outcomes.asr.reference` (main diagnosis starting
   with one of `prefixes`; "" = all admissions), for the age-period-cohort models.
Outputs (temporary): year, mun, sex, age_group, outcome, admissions, underlying; year, uf, sex, age_group, series,
admissions.
"""
import os
import re
import struct
import sys
import tempfile

import numpy as np
import pandas as pd
from pyreaddbc import dbc2dbf

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config["outcomes"]
pg = sm.config["population"]["age_groups"]
ag = cfg["apc"]["age_groups"]
year = int(sm.wildcards.year)
BASE = ["IDENT", "ANO_CMPT", "MUNIC_RES", "SEXO", "COD_IDADE", "IDADE", "DIAG_PRINC", "DIAG_SECUN"]
SEC = [f"DIAGSEC{i}" for i in range(1, 10)]


def read_available(path, wanted):
    """Columns of `wanted` present in the file (the dBase reader of scripts/development/dbc_reader.py, which fails on
    a missing column, adapted to read the optional DIAGSEC fields in one pass)."""
    with tempfile.TemporaryDirectory() as tmp:
        dbf = os.path.join(tmp, "x.dbf")
        dbc2dbf(str(path), dbf)
        raw = open(dbf, "rb").read()
    n_rows, header_len, record_len = struct.unpack("<IHH", raw[4:12])
    fields, pos, start = {}, 32, 1
    while raw[pos] != 0x0D:
        name = raw[pos:pos + 11].split(b"\0")[0].decode().upper()
        fields[name] = (start, raw[pos + 16])
        start += raw[pos + 16]
        pos += 32
    rec = np.frombuffer(raw, dtype=np.uint8, count=n_rows * record_len, offset=header_len).reshape(n_rows, record_len)
    rec = rec[rec[:, 0] != ord("*")]
    out = {}
    for c in [c for c in wanted if c in fields]:
        s, length = fields[c]
        col = np.ascontiguousarray(rec[:, s:s + length]).view(f"S{length}").ravel()
        out[c] = pd.Series(col).str.decode("latin-1").str.strip()
    return pd.DataFrame(out)


def pattern(codes):
    return re.compile(r"\*(?:" + "|".join(re.escape(c) for c in codes) + ")")


mention = {n: o for n, o in cfg["definitions"].items() if o.get("source") == "any_mention"}
mun_parts, uf_parts, n_sec = [], [], {}
for path in sm.input.files:
    d = read_available(path, BASE + SEC)
    missing = [c for c in BASE if c not in d.columns]
    if missing:
        raise ValueError(f"{path}: columns {missing} not in the file")
    if not (d["ANO_CMPT"] == str(year)).all():
        raise ValueError(f"{path}: competence year differs from {year}")
    d = d[d["IDENT"] == "1"].reset_index(drop=True)
    unit, value = d["COD_IDADE"], pd.to_numeric(d["IDADE"], errors="coerce")
    age = pd.Series(np.nan, index=d.index)
    age[unit.isin(["0", "1", "2", "3"])] = 0
    age[unit == "4"] = value
    age[unit == "5"] = 100 + value
    sex = pd.Series(np.select([d["SEXO"] == "1", d["SEXO"].isin(["2", "3"])], [1, 2], 0), index=d.index)
    main = d["DIAG_PRINC"].str.upper()
    sec_cols = ["DIAG_SECUN"] + [c for c in SEC if c in d.columns]
    chain = "*" + main
    for c in sec_cols:
        v = d[c].str.upper()
        chain = chain + np.where((v != "") & (v != "0000"), "*" + v, "")
        n_sec[c] = n_sec.get(c, 0) + int(((v != "") & (v != "0000")).sum())
    mun = d["MUNIC_RES"].str[:6]
    g_mun = (np.minimum(age // int(pg["width"]) * int(pg["width"]), int(pg["top"]))).astype("Int64")
    g_uf = (np.minimum(age // int(ag["width"]) * int(ag["width"]), int(ag["top"]))).astype("Int64")
    masks = {}
    for name, o in cfg["definitions"].items():
        if o.get("source", "underlying") == "underlying":
            masks[name] = (main.str[:3].isin(o["codes"]), None)
        else:
            hit = chain.str.contains(pattern(o["any"]))
            excl = chain.str.contains(pattern(o["exclude_any"])) if o.get("exclude_any") else False
            masks[name] = (hit & ~excl, main.str.startswith(tuple(o["any"])))
    for name, r in cfg["asr"]["reference"].items():
        masks[name] = (main.str.startswith(tuple(r["prefixes"])), None)
    for name, (m, under) in masks.items():   # aggregated per file (the all-admissions series has every record)
        uf_parts.append(pd.DataFrame({"year": year, "uf": mun[m].str[:2], "sex": sex[m], "age_group": g_uf[m],
                                      "series": name, "admissions": 1}).groupby(
            ["year", "uf", "sex", "age_group", "series"], dropna=False)["admissions"].sum().reset_index())
        if name in mention:
            mun_parts.append(pd.DataFrame({"year": year, "mun": mun[m], "sex": sex[m], "age_group": g_mun[m],
                                           "outcome": name, "admissions": 1, "underlying": under[m].astype(int)}))
    print(f"{os.path.basename(path)}: {len(d):,} type-1 AIH; secondary fields {sec_cols}", file=sys.stderr)

k_mun = ["year", "mun", "sex", "age_group", "outcome"]
k_uf = ["year", "uf", "sex", "age_group", "series"]
mun_t = pd.concat(mun_parts).groupby(k_mun, dropna=False)[["admissions", "underlying"]].sum().reset_index()
uf_t = pd.concat(uf_parts).groupby(k_uf, dropna=False)["admissions"].sum().reset_index()
gz = {"method": "gzip", "compresslevel": 6, "mtime": 0}
mun_t.to_csv(sm.output.multiple, sep="\t", index=False, compression=gz)
uf_t.to_csv(sm.output.state_age, sep="\t", index=False, compression=gz)
print(f"{year}: secondary diagnoses recorded {n_sec}; any mention "
      + "; ".join(f"{n} {int(g['admissions'].sum()):,} ({100 * g['underlying'].sum() / g['admissions'].sum():.0f}% "
                  f"as main diagnosis)" for n, g in mun_t.groupby("outcome"))
      + "; series " + "; ".join(f"{n} {int(v):,}" for n, v in uf_t.groupby("series")["admissions"].sum().items()),
      file=sys.stderr)
