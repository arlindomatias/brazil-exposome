#!/usr/bin/env python3
"""Count deaths of all causes (and of cancer, for checking) in the DATASUS SIM files.

Reads $DATA/datasus_sim/DORES/DOBR<year>.dbc and writes one aggregated table:
    $DATA/datasus_sim/deaths_all_causes_by_month_uf.tsv
with columns year, month, uf, deaths_all, deaths_cancer:
    year           year of the source file
    month          month of death from DTOBITO (DDMMYYYY); empty when the date is incomplete
    uf             first 2 digits of CODMUNRES (state of residence); "unknown" when missing or not a
                   Brazilian state code
    deaths_all     deaths of all causes
    deaths_cancer  deaths with underlying cause C00-C97 (same rule as sim_cancer.db)

Usage (conda env `datasus`, see datasus.yaml):
    conda run -n datasus python sim_all_causes.py [--years 1996 2024]
"""
import argparse
import os
import struct
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from pyreaddbc import dbc2dbf

SIM_DIR = Path(os.environ["DATA"]) / "datasus_sim"
UF_CODES = {"11", "12", "13", "14", "15", "16", "17", "21", "22", "23", "24", "25", "26", "27", "28",
            "29", "31", "32", "33", "35", "41", "42", "43", "50", "51", "52", "53"}
FIELDS = ["DTOBITO", "CODMUNRES", "CAUSABAS"]


def read_fields(path, wanted):
    """Read only the wanted fields of a DBF file as stripped text (numpy, fixed-width records)."""
    with open(path, "rb") as f:
        header = f.read(32)
        n_rows, header_len, record_len = struct.unpack("<IHH", header[4:12])
        offsets, pos = {}, 1
        while True:
            desc = f.read(32)
            if desc[0] == 0x0D:
                break
            name, length = desc[:11].split(b"\0")[0].decode().upper(), desc[16]
            offsets[name] = (pos, length)
            pos += length
        f.seek(header_len)
        raw = np.frombuffer(f.read(n_rows * record_len), dtype=np.uint8)
    rec = raw[: n_rows * record_len].reshape(n_rows, record_len)
    rec = rec[rec[:, 0] != ord("*")]  # drop records flagged as deleted
    out = {}
    for name in wanted:
        start, length = offsets[name]
        col = np.ascontiguousarray(rec[:, start:start + length]).view(f"S{length}").ravel()
        out[name] = pd.Series(col).str.decode("latin-1").str.strip()
    return pd.DataFrame(out)


def count_year(year):
    src = SIM_DIR / "DORES" / f"DOBR{year}.dbc"
    with tempfile.TemporaryDirectory() as tmp:
        dbf = Path(tmp) / f"DOBR{year}.dbf"
        dbc2dbf(str(src), str(dbf))
        df = read_fields(dbf, FIELDS)
    month = df["DTOBITO"].str[2:4].where(df["DTOBITO"].str.len() == 8, "")
    uf = df["CODMUNRES"].str[:2].where(df["CODMUNRES"].str[:2].isin(UF_CODES), "unknown")
    cancer = df["CAUSABAS"].str[:1].eq("C")
    counts = (pd.DataFrame({"year": year, "month": month, "uf": uf, "cancer": cancer})
              .groupby(["year", "month", "uf"], as_index=False)
              .agg(deaths_all=("cancer", "size"), deaths_cancer=("cancer", "sum")))
    print(f"{year}: {len(df):,} deaths, {int(cancer.sum()):,} cancer, "
          f"{int((uf == 'unknown').sum()):,} unknown state, {int((month == '').sum()):,} without month", flush=True)
    return counts


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--years", nargs=2, type=int, default=[1996, 2024], metavar=("FIRST", "LAST"))
    p.add_argument("--out", default=str(SIM_DIR / "deaths_all_causes_by_month_uf.tsv"))
    args = p.parse_args()
    table = pd.concat([count_year(y) for y in range(args.years[0], args.years[1] + 1)], ignore_index=True)
    table.to_csv(args.out, sep="\t", index=False)
    print(f"Wrote {args.out}: {len(table):,} rows, {table['deaths_all'].sum():,} deaths")


if __name__ == "__main__":
    main()
