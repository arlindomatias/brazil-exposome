"""SISAGUA semestral control analyses of treated water per municipality and year (Snakemake script).

Input: one zip per year with one CSV (";"-separated, latin-1, header names; decimal comma). Rows = one analysis
(supply solution x monitoring point x sample date x parameter). Kept: treated water (every monitoring point except
the raw-water intake, config `sisagua.raw_water_point`). Municipality = CO_MUNICIPIO_IBGE (6 digits); the codes
of the Federal District administrative regions (53xxxx) are merged into Brasília (530010).

Nothing is discarded (user decision 2026-12-05): each kind of pesticide result is counted separately, so the
comparison step can set apart the suspect ones:
- pesticide_analyses: all pesticide analyses;
- pesticide_censored: result "MENOR_LD" / "MENOR_LQ" (below the detection / quantification limit);
- pesticide_numeric: numeric result > 0 (what a naive reading calls a detection);
- pesticide_at_limit: numeric result exactly equal to the LD or LQ of the same row (a limit typed as a result);
- pesticide_many: numeric results in samples where >= `many_pesticides` pesticides are numeric (sample = solution,
  facility, point, collection date, sample label);
- pesticide_above_vmp: numeric result above the maximum allowed value (VMP) of the row;
- pesticide_clean: numeric, not at the limit, not in a "many" sample (one possible cleaned detection count);
- pesticide_samples: distinct samples with pesticide analyses;
- nitrate_analyses, nitrate_numeric, nitrate_above_limit (> `nitrate_limit` mg/L N), nitrate_median (median of the
  numeric results; censored results not used).

Output data/municipality_sisagua.tsv: mun, year, the columns above.
"""
import csv
import io
import re
import sys
import zipfile
from collections import defaultdict

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config["sisagua"]
many = int(cfg["many_pesticides"])
NUM = re.compile(r"^-?\d+(?:[.,]\d+)?$")


def number(x):
    return float(x.replace(",", ".")) if x and NUM.match(x) else None


rows = []
for year, path in zip([int(y) for y in sm.params.years], sm.input):
    z = zipfile.ZipFile(path)
    [member] = [n for n in z.namelist() if n.lower().endswith(".csv")]
    f = io.TextIOWrapper(z.open(member), encoding="latin-1", newline="")
    r = csv.reader(f, delimiter=";")
    h = next(r)
    ix = {k.strip().upper(): i for i, k in enumerate(h)}
    par = ix.get("PAARAMETRO", ix.get("PARAMETRO"))
    need = ["CO_MUNICIPIO_IBGE", "PT_MONITORAMENTO", "GRUPO_PARAMETROS", "RESULTADO", "LD", "LQ", "VMP",
            "NU_SOLUCAO_ABASTECIMENTO", "NO_ETA", "DT_COLETA", "AMOSTRA", "NU_ANO"]
    missing = [c for c in need if c not in ix] + (["PARAMETRO"] if par is None else [])
    if missing:
        raise ValueError(f"{path}: columns {missing} missing; header {h}")
    counts = defaultdict(lambda: defaultdict(int))
    nitrate = defaultdict(list)
    samples_by_mun = defaultdict(set)     # municipality -> distinct pesticide samples
    sample_numeric = defaultdict(list)   # sample -> list of (mun, at_limit, above_vmp) of numeric pesticide results
    n_rows = n_raw = 0
    other_years = defaultdict(int)
    for row in r:
        n_rows += 1
        if row[ix["NU_ANO"]] != str(year):
            other_years[row[ix["NU_ANO"]]] += 1
        if row[ix["PT_MONITORAMENTO"]] == cfg["raw_water_point"]:
            n_raw += 1
            continue
        mun = row[ix["CO_MUNICIPIO_IBGE"]][:6]
        if mun.startswith("53"):  # Federal District administrative regions -> Brasília, the only DF municipality
            mun = "530010"
        res = row[ix["RESULTADO"]].strip()
        v = number(res)
        if row[ix["GRUPO_PARAMETROS"]] == cfg["pesticide_group"]:
            c = counts[mun]
            c["pesticide_analyses"] += 1
            key = (row[ix["NU_SOLUCAO_ABASTECIMENTO"]], row[ix["NO_ETA"]], row[ix["PT_MONITORAMENTO"]],
                   row[ix["DT_COLETA"]], row[ix["AMOSTRA"]])
            samples_by_mun[mun].add(key)
            if res.upper() in ("MENOR_LD", "MENOR_LQ"):
                c["pesticide_censored"] += 1
            elif v is not None and v > 0:
                ld, lq, vmp = number(row[ix["LD"]]), number(row[ix["LQ"]]), number(row[ix["VMP"]])
                at_limit = (ld is not None and v == ld) or (lq is not None and v == lq)
                above = vmp is not None and v > vmp
                c["pesticide_numeric"] += 1
                c["pesticide_at_limit"] += at_limit
                c["pesticide_above_vmp"] += above
                sample_numeric[key].append((mun, at_limit))
        elif row[par] == cfg["nitrate"]:
            c = counts[mun]
            c["nitrate_analyses"] += 1
            if v is not None:
                c["nitrate_numeric"] += 1
                c["nitrate_above_limit"] += v > float(cfg["nitrate_limit"])
                nitrate[mun].append(v)
    for key, items in sample_numeric.items():
        flagged = len(items) >= many
        for mun, at_limit in items:
            if flagged:
                counts[mun]["pesticide_many"] += 1
            elif not at_limit:
                counts[mun]["pesticide_clean"] += 1
    for mun, c in counts.items():
        rec = dict(mun=mun, year=year, **c)
        rec["pesticide_samples"] = len(samples_by_mun.get(mun, ()))
        rec["nitrate_median"] = float(np.median(nitrate[mun])) if nitrate[mun] else np.nan
        rows.append(rec)
    print(f"{year}: {n_rows:,} rows, {n_raw:,} raw-water rows dropped, {len(counts)} municipalities; "
          f"rows of another NU_ANO {dict(other_years)}", file=sys.stderr)

cols = ["pesticide_analyses", "pesticide_censored", "pesticide_numeric", "pesticide_at_limit", "pesticide_many",
        "pesticide_above_vmp", "pesticide_clean", "pesticide_samples", "nitrate_analyses", "nitrate_numeric",
        "nitrate_above_limit", "nitrate_median"]
out = pd.DataFrame(rows).reindex(columns=["mun", "year"] + cols)
counts_cols = [c for c in cols if c != "nitrate_median"]
out[counts_cols] = out[counts_cols].fillna(0).astype(int)
out = out.sort_values(["year", "mun"])
out.to_csv(sm.output[0], sep="\t", index=False, float_format="%.4g")
tot = out.groupby("year")[counts_cols].sum()
with pd.option_context("display.width", 250, "display.max_columns", 30):
    print(tot.to_string(), file=sys.stderr)
    print("municipalities with pesticide analyses per year:",
          out[out["pesticide_analyses"] > 0].groupby("year").size().to_dict(), file=sys.stderr)
