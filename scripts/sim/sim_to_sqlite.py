#!/usr/bin/env python3
"""Load DATASUS SIM mortality files (.dbc) into a SQLite database for browsing.

Usage examples:
    python sim_to_sqlite.py --years 2023 2024 --cancer-only
    python sim_to_sqlite.py --cancer-only --selected-columns --db $DATA/datasus_sim/sim_cancer.db
    python sim_to_sqlite.py --cancer-only --columns DTOBITO CAUSABAS SEXO IDADE --db cancer.db
    python sim_to_sqlite.py --query "SELECT ANO, COUNT(*) FROM obitos GROUP BY ANO"

Input files:  $DATA/datasus_sim/DORES/DOBR<year>.dbc
Database:     $DATA/datasus_sim/sim.sqlite (change with --db)

All rows go into one table, `obitos`, with an extra ANO (year) column. Columns
that exist only in some years are added as needed and stay NULL elsewhere.
All values are stored as text, exactly as in the source files.

Requires: pandas, numpy, pyreaddbc (pip install pyreaddbc).
"""
import argparse
import os
import sqlite3
import struct
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from pyreaddbc import dbc2dbf

SIM_DIR = Path(os.environ["DATA"]) / "datasus_sim"

# Columns kept with --selected-columns (time, cause, person, place, care)
SELECTED_COLUMNS = [
    "DTOBITO", "DTNASC",
    "CAUSABAS", "LINHAA", "LINHAB", "LINHAC", "LINHAD", "LINHAII",
    "IDADE", "SEXO", "RACACOR", "ESTCIV", "ESC", "OCUP",
    "CODMUNRES", "CODMUNOCOR", "LOCOCOR",
    "ASSISTMED", "NECROPSIA", "ATESTANTE",
]


def read_dbf(path, cancer_only=False, columns=None):
    """Read a DBF file fast with numpy (all fields as text).

    columns: keep only these fields, in this order; fields missing from the file
    are returned empty (NULL in the database).
    """
    with open(path, "rb") as f:
        header = f.read(32)
        n_rows, header_len, record_len = struct.unpack("<IHH", header[4:12])
        fields = []
        while True:
            desc = f.read(32)
            if desc[0] == 0x0D:  # end of field descriptors
                break
            # Upper-case names: older files mix cases and SQLite names are case-insensitive
            fields.append((desc[:11].split(b"\0")[0].decode().upper(), desc[16]))
        f.seek(header_len)
        raw = np.frombuffer(f.read(n_rows * record_len), dtype=np.uint8)
    records = raw[: n_rows * record_len].reshape(n_rows, record_len)
    records = records[records[:, 0] != ord("*")]  # drop records flagged as deleted

    # Byte offset of each field (position 0 is the deletion flag)
    offsets, pos = {}, 1
    for name, length in fields:
        offsets[name] = (pos, length)
        pos += length

    if cancer_only:  # ICD-10 chapter II, malignant neoplasms: C00-C97
        start, _ = offsets["CAUSABAS"]
        records = records[records[:, start] == ord("C")]

    data = {}
    for name in columns or offsets:
        if name not in offsets:
            data[name] = pd.Series([None] * len(records), dtype=object)
            continue
        start, length = offsets[name]
        col = np.ascontiguousarray(records[:, start : start + length]).view(f"S{length}").ravel()
        data[name] = pd.Series(col).str.decode("latin-1").str.strip()
    return pd.DataFrame(data)


def add_missing_columns(con, table, columns):
    existing = {row[1].upper() for row in con.execute(f"PRAGMA table_info({table})")}
    for col in columns:
        if existing and col.upper() not in existing:
            con.execute(f'ALTER TABLE {table} ADD COLUMN "{col}" TEXT')


def build(db, years, cancer_only, columns=None):
    con = sqlite3.connect(db)
    for year in years:
        src = SIM_DIR / "DORES" / f"DOBR{year}.dbc"
        if not src.exists():
            print(f"skip {year}: {src} not found")
            continue
        if _has_table(con):  # reloading a year replaces it instead of duplicating rows
            con.execute("DELETE FROM obitos WHERE ANO = ?", (str(year),))
        with tempfile.TemporaryDirectory() as tmp:
            dbf = Path(tmp) / f"DOBR{year}.dbf"
            dbc2dbf(str(src), str(dbf))
            df = read_dbf(dbf, cancer_only, columns)
        df.insert(0, "ANO", str(year))
        add_missing_columns(con, "obitos", df.columns)
        df.to_sql("obitos", con, if_exists="append", index=False, chunksize=50_000)
        con.commit()
        empty = [c for c in df.columns if df[c].isna().all()]
        note = f" (absent in this year: {', '.join(empty)})" if empty and len(df) else ""
        print(f"{year}: {len(df):,} rows, {df.shape[1] - 1} columns{note}")
    table_cols = {row[1] for row in con.execute("PRAGMA table_info(obitos)")}
    for col in ("ANO", "CAUSABAS", "DTOBITO", "CODMUNRES"):
        if col not in table_cols:
            continue
        con.execute(f"CREATE INDEX IF NOT EXISTS idx_{col} ON obitos({col})")
    con.commit()
    con.close()


def _has_table(con):
    return con.execute("SELECT 1 FROM sqlite_master WHERE name = 'obitos'").fetchone() is not None


def query(db, sql):
    with sqlite3.connect(db) as con:
        print(pd.read_sql_query(sql, con).to_string(index=False))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--years", nargs="+", type=int, default=list(range(1996, 2025)),
                   help="years to load (default: 1996-2024)")
    p.add_argument("--cancer-only", action="store_true",
                   help="keep only deaths with underlying cause C00-C97")
    p.add_argument("--columns", nargs="+", type=str.upper,
                   help="keep only these columns (default: all); CAUSABAS is needed for --cancer-only")
    p.add_argument("--selected-columns", action="store_true",
                   help="keep only SELECTED_COLUMNS (defined at the top of this script)")
    p.add_argument("--db", default=str(SIM_DIR / "sim.sqlite"), help="SQLite file")
    p.add_argument("--query", help="run a SQL query on an existing database and print the result")
    args = p.parse_args()

    if args.query:
        query(args.db, args.query)
    else:
        columns = SELECTED_COLUMNS if args.selected_columns else args.columns
        build(args.db, args.years, args.cancer_only, columns)
        query(args.db, "SELECT ANO, COUNT(*) AS n FROM obitos GROUP BY ANO ORDER BY ANO")


if __name__ == "__main__":
    main()
