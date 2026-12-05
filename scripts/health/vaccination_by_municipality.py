"""Doses applied and target population per municipality, year and vaccine from the SI-PNI coverage files
(Snakemake script).

Inputs: DATASUS PNI national files CPNIBR<yy>.DBF (plain dBase; one row per municipality x age group x
immunobiological x dose: QT_DOSE doses applied, POP target population). Only the rows of config `vaccination.vaccines`
(IMUNO with its FX_ETARIA and DOSE codes) are kept. Municipality = first 6 digits of MUNIC. Distrito Federal: the
administrative regions (MUNIC starting `df_regions_prefix`, doses without population) are merged into 530010, whose
population row has FX_ETARIA = last two digits of IMUNO. Codes still outside the IBGE mesh are dropped and logged.
Checks: every vaccine has rows in every year; outside the DF, one row per municipality x year x vaccine.

Output data/municipality_vaccination.tsv: mun, year, vaccine (IMUNO code), doses, population.
"""
import struct
import sys

import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config["vaccination"]
vacc = {k: (v[0], set(v[1])) for k, v in cfg["vaccines"].items()}
mesh = set(pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str})["mun"])


def read_dbf(path):
    raw = open(path, "rb").read()
    n, hl, rl = struct.unpack("<IHH", raw[4:12])
    fields, pos = [], 32
    while raw[pos] != 0x0D:
        fields.append((raw[pos:pos + 11].split(b"\0")[0].decode(), raw[pos + 16]))
        pos += 32
    rows = []
    for i in range(n):
        r = raw[hl + i * rl: hl + (i + 1) * rl]
        if r[:1] == b"*":            # deleted record
            continue
        s, d = 1, {}
        for name, length in fields:
            d[name] = r[s:s + length].decode("latin-1").strip()
            s += length
        rows.append(d)
    return pd.DataFrame(rows)


out = []
for path in sm.input.files:
    d = read_dbf(path)
    mun = d["MUNIC"].str[:6].where(~d["MUNIC"].str.startswith(cfg["df_regions_prefix"]), "530010")
    keep = [i in vacc and ds in vacc[i][1] and (f == vacc[i][0] or (m == "530010" and f == i[-2:]))
            for i, f, ds, m in zip(d["IMUNO"], d["FX_ETARIA"], d["DOSE"], mun)]
    d = d.assign(mun=mun)[keep]
    d = d.assign(year=d["ANO"].astype(int), vaccine=d["IMUNO"],
                 doses=pd.to_numeric(d["QT_DOSE"]).fillna(0).astype(int),
                 population=pd.to_numeric(d["POP"]).fillna(0).astype(int))
    missing = set(vacc) - set(d["vaccine"])
    if missing:
        raise ValueError(f"{path}: vaccines {sorted(missing)} without rows")
    outside = d[~d["mun"].isin(mesh)]
    if len(outside):
        print(f"{path}: {len(outside)} rows outside the mesh dropped ({outside['doses'].sum():,} doses, codes "
              f"{sorted(outside['mun'].unique())[:10]})", file=sys.stderr)
    d = d[d["mun"].isin(mesh)]
    dup = d[d.duplicated(["mun", "year", "vaccine"], keep=False) & (d["mun"] != "530010")]
    if len(dup):
        raise ValueError(f"{path}: duplicated municipality x vaccine rows:\n{dup}")
    d = d.groupby(["mun", "year", "vaccine"], as_index=False)[["doses", "population"]].sum()
    out.append(d)
    t = d.groupby("vaccine")[["doses", "population"]].sum()
    print(f"{path}: {d['mun'].nunique()} municipalities; Brazil coverage "
          f"{(100 * t['doses'] / t['population']).round(1).to_dict()}", file=sys.stderr)
out = pd.concat(out).sort_values(["mun", "year", "vaccine"])
out.to_csv(sm.output[0], sep="\t", index=False)
