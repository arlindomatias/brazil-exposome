"""Resident population from the DATASUS POPSVS files (one zip per year, a dBase file inside).

Snakemake script. Each file has one row per municipality x sex x single age (0-79, 80 = 80 and over).
Writes data/population_uf_sex_age.tsv (year, uf, sex, age, population; uf = first 2 digits of the
municipality code) and results/population_by_year.tsv (year, population).
"""
import io
import re
import struct
import sys
import zipfile

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")


def read_dbf(raw):
    """Fixed-width dBase records -> DataFrame of stripped text columns."""
    n_rows, header_len, record_len = struct.unpack("<IHH", raw[4:12])
    fields, pos = [], 32
    while raw[pos] != 0x0D:
        fields.append((raw[pos:pos + 11].split(b"\0")[0].decode().upper(), raw[pos + 16]))
        pos += 32
    rec = np.frombuffer(raw, dtype=np.uint8, count=n_rows * record_len, offset=header_len)
    rec = rec.reshape(n_rows, record_len)
    rec = rec[rec[:, 0] != ord("*")]  # drop records flagged as deleted
    out, start = {}, 1
    for name, length in fields:
        col = np.ascontiguousarray(rec[:, start:start + length]).view(f"S{length}").ravel()
        out[name] = pd.Series(col).str.decode("latin-1").str.strip()
        start += length
    return pd.DataFrame(out)


frames = []
for path in sm.input.zips:
    year = 2000 + int(re.search(r"POPSBR(\d\d)\.zip$", path).group(1))
    with zipfile.ZipFile(path) as zf:
        [member] = [m for m in zf.namelist() if m.lower().endswith(".dbf")]
        df = read_dbf(zf.read(member))
    if set(df["ANO"].astype(int)) != {year}:
        raise ValueError(f"{path}: ANO {sorted(df['ANO'].unique())} does not match the file name ({year})")
    df = pd.DataFrame({
        "year": year,
        "uf": df["COD_MUN"].str[:2],
        "sex": df["SEXO"].map({"1": "male", "2": "female"}),
        "age": df["IDADE"].astype(int),
        "population": df["POP"].astype(np.int64),
    })
    if df["sex"].isna().any():
        raise ValueError(f"{path}: unexpected SEXO codes")
    frames.append(df.groupby(["year", "uf", "sex", "age"], as_index=False)["population"].sum())
    print(f"{year}: {len(df):,} rows, population {df['population'].sum():,}", file=sys.stderr)

pop = pd.concat(frames, ignore_index=True)
pop.to_csv(sm.output.detail, sep="\t", index=False)
pop.groupby("year", as_index=False)["population"].sum().to_csv(sm.output.total, sep="\t", index=False)
