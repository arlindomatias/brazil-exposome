"""Shared reader for the DATASUS POPSVS population files (one zip per year with a dBase file inside)."""
import struct
import zipfile

import numpy as np
import pandas as pd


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


def read_popsvs_zip(path):
    """The dBase table inside one POPSBRyy.zip, as text columns (COD_MUN, ANO, SEXO, IDADE, POP)."""
    with zipfile.ZipFile(path) as zf:
        [member] = [m for m in zf.namelist() if m.lower().endswith(".dbf")]
        return read_dbf(zf.read(member))
