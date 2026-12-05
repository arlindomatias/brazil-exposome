"""Shared reader for DATASUS .dbc files (compressed dBase), restricted to the needed columns.

read_dbc(path, columns) -> DataFrame of stripped text columns; pyreaddbc expands the .dbc into a temporary .dbf,
whose fixed-width records are sliced with numpy (records flagged as deleted are dropped). Fails when a column is
missing. (scripts/health/cnes_by_municipality.py and scripts/mortality/sim_deaths_by_municipality.py keep their own
copy of the same function, written before this module.)
"""
import os
import struct
import tempfile

import numpy as np
import pandas as pd
from pyreaddbc import dbc2dbf


def read_dbc(path, columns):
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
