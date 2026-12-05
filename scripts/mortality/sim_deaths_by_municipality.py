"""Deaths of one DATASUS SIM year by municipality, sex, age group and underlying cause (Snakemake script).

Input: one national DOBR<year>.dbc (all causes), read with pyreaddbc (dbc -> dbf) and a fixed-width numpy dBase
reader restricted to CODMUNRES, SEXO, IDADE, CAUSABAS (no other column is read; records flagged as deleted dropped).
Coding (checked 1996, 2005, 2024):
- mun = first 6 digits of CODMUNRES (7 digits until 2005, 6 after); prefixes in config `sim.recode_prefix` are
  recoded (Rio de Janeiro administrative regions 3345xx -> 330455, 1996-1998); codes ending in 0000 (municipality
  unknown, state known) and other codes outside the current mesh are KEPT (reported by the merge rule);
- sex: SEXO 1 male, 2 female, anything else -> 0 (unknown);
- age: IDADE unit digit + value; units 0-3 (minutes, hours, days, months) -> 0 years, 4 -> value in years, 5 -> 100 +
  value; 9, blank or other -> unknown (empty age_group). Grouped by config `population.age_groups`;
- cause = first 3 characters of CAUSABAS (final underlying cause, ICD-10 category).
Year = year of the file.

Output (temporary) data/sim_deaths/<year>.tsv.gz: year, mun, sex, age_group, cause, deaths (non-zero cells only).
"""
import os
import struct
import sys
import tempfile

import numpy as np
import pandas as pd
from pyreaddbc import dbc2dbf

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
groups = sm.config["population"]["age_groups"]
width, top = int(groups["width"]), int(groups["top"])
year = int(sm.wildcards.year)
COLUMNS = ["CODMUNRES", "SEXO", "IDADE", "CAUSABAS"]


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


d = read_dbc(sm.input.dbc, COLUMNS)
unit = d["IDADE"].str[:1]
value = pd.to_numeric(d["IDADE"].str[1:], errors="coerce")
valid = d["IDADE"].str.fullmatch(r"\d{3}")
age = pd.Series(np.nan, index=d.index)
age[valid & unit.isin(["0", "1", "2", "3"])] = 0
age[valid & (unit == "4")] = value
age[valid & (unit == "5")] = 100 + value
age_group = (np.minimum(age // width * width, top)).astype("Int64")
sex = d["SEXO"].where(d["SEXO"].isin(["1", "2"]), "0").astype(int)
cause = d["CAUSABAS"].str[:3]
bad_cause = ~cause.str.fullmatch(r"[A-Z]\d\d")
if bad_cause.any():
    raise ValueError(f"{year}: {bad_cause.sum()} underlying causes are not ICD-10 categories, e.g. "
                     f"{cause[bad_cause].unique()[:5].tolist()}")
mun = d["CODMUNRES"].str[:6]
for prefix, code in sm.config["sim"].get("recode_prefix", {}).items():
    hit = mun.str.startswith(prefix)
    if hit.any():
        print(f"{year}: {hit.sum():,} deaths with codes {prefix}xx recoded to {code}", file=sys.stderr)
    mun = mun.where(~hit, code)
out = (pd.DataFrame({"year": year, "mun": mun, "sex": sex, "age_group": age_group, "cause": cause})
       .groupby(["year", "mun", "sex", "age_group", "cause"], dropna=False).size().rename("deaths").reset_index())
if out["deaths"].sum() != len(d):
    raise ValueError(f"{year}: aggregated deaths differ from records")
out.to_csv(sm.output[0], sep="\t", index=False, compression={"method": "gzip", "compresslevel": 6, "mtime": 0})
print(f"{year}: {len(d):,} deaths, {len(out):,} cells; unknown sex {(sex == 0).sum():,}, unknown age "
      f"{age.isna().sum():,}, municipality code ending in 0000 {mun.str[2:].eq('0000').sum():,}, blank municipality "
      f"{mun.eq('').sum():,}; cancer (C) {cause.str.startswith('C').sum():,}", file=sys.stderr)
