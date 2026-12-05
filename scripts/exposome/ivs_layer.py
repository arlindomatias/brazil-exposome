"""Social vulnerability layer of the municipal exposome: IVS (IPEA) per municipality (Snakemake script).

Source (config `ivs`): the full municipal database of the Atlas da Vulnerabilidade Social (IPEA), downloaded by hand
into $DATA/<dataset>/: a zip with one .xlsx (sheet 1 "Dados brutos IVS": one row per territory x year x colour x
sex x urban/rural, header in row 1). Read with a streaming stdlib reader (no openpyxl): cells are placed by their
reference (empty cells are omitted in the XML); numbers come as numeric cells ("0.383") or text with a decimal comma
("0,434"); "-" or empty = missing. Rows kept: `level` (municipalities, not their human development units), the
`breakdown` totals and the census `years`; municipality = column municipio_6digt.

Checks: one row per municipality and year; IVS = mean of its three dimensions (|diff| <= 0.002, rounding); the
`checks` indicators equal the socioeconomic layer (same census microdata; logged, max |diff|).

Outputs results/layer_ivs.tsv (mun, year, variables; census years without IVS are empty) and
results/layer_ivs_variables.tsv (dictionary, scripts/exposome/layer_summary.py).
"""
import io
import re
import sys
import zipfile
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.scriptdir)
from layer_summary import summarise  # noqa: E402

cfg = sm.config["ivs"]
years = [int(y) for y in sm.params.years]
ivs_years = {str(int(y)) for y in cfg["years"]}
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"

outer = zipfile.ZipFile(sm.input.ivs)
[xlsx] = [n for n in outer.namelist() if n.endswith(".xlsx")]
book = zipfile.ZipFile(io.BytesIO(outer.read(xlsx)))

strings = []
with book.open("xl/sharedStrings.xml") as f:
    for _, el in ET.iterparse(f):
        if el.tag == NS + "si":
            strings.append("".join(t.text or "" for t in el.iter(NS + "t")))
            el.clear()


def col_index(ref):
    n = 0
    for ch in re.match(r"[A-Z]+", ref).group(0):
        n = n * 26 + ord(ch) - 64
    return n - 1


def rows(sheet):
    with book.open(sheet) as f:
        for _, el in ET.iterparse(f):
            if el.tag == NS + "row":
                vals = {}
                for c in el.iter(NS + "c"):
                    v = c.find(NS + "v")
                    x = v.text if v is not None else ""
                    if c.get("t") == "s" and x:
                        x = strings[int(x)]
                    vals[col_index(c.get("r"))] = x
                yield vals
                el.clear()


def number(x):
    if x is None or x in ("", "-"):
        return np.nan
    return float(str(x).replace(",", "."))


it = rows("xl/worksheets/sheet1.xml")
h = next(it)
ix = {h[i]: i for i in sorted(h)}
keep = list(cfg["variables"]) + list(cfg["checks"])
missing_cols = [c for c in keep + ["nivel", "ano", "municipio_6digt"] + list(cfg["breakdown"]) if c not in ix]
if missing_cols:
    raise ValueError(f"columns not in the IVS sheet: {missing_cols}")
records = []
for r in it:
    if r.get(ix["nivel"]) != cfg["level"] or r.get(ix["ano"]) not in ivs_years:
        continue
    if any(r.get(ix[k]) != v for k, v in cfg["breakdown"].items()):
        continue
    rec = dict(mun=r.get(ix["municipio_6digt"]), year=int(r.get(ix["ano"])))
    rec.update({c: number(r.get(ix[c])) for c in keep})
    records.append(rec)
raw = pd.DataFrame(records)
if raw.duplicated(["mun", "year"]).any():
    raise ValueError("repeated municipality x year rows")
print(f"IVS rows kept: {raw.groupby('year').size().to_dict()}", file=sys.stderr)

dims = ["ivs_infraestrutura_urbana", "ivs_capital_humano", "ivs_renda_e_trabalho"]
d = (raw[dims].mean(axis=1) - raw["ivs"]).abs()
print(f"IVS vs mean of dimensions: max |diff| {d.max():.4f}", file=sys.stderr)
if d.max() > 0.002:
    raise ValueError("IVS is not the mean of its three dimensions")

coords = pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str})
muns = pd.Index(sorted(coords["mun"]), name="mun")
extra = set(raw["mun"]) - set(muns)
if extra:
    raise ValueError(f"IVS municipality codes outside the mesh: {sorted(extra)[:5]}")

soc = pd.read_csv(sm.input.socioeconomic, sep="\t", dtype={"mun": str}).set_index(["mun", "year"])
for col, var in cfg["checks"].items():
    both = raw.set_index(["mun", "year"])[col].dropna()
    other = soc[var].reindex(both.index)
    ok = other.notna()
    print(f"check {col} vs socioeconomic {var}: {ok.sum()} pairs, max |diff| {(both[ok] - other[ok]).abs().max():.3f}, "
          f"Spearman {both[ok].corr(other[ok], method='spearman'):.4f}", file=sys.stderr)

layer = pd.DataFrame(index=pd.MultiIndex.from_product([muns, years], names=["mun", "year"]))
meta = []
r = raw.set_index(["mun", "year"])
for col, v in cfg["variables"].items():
    name = v.get("name", col)
    layer[name] = r[col].reindex(layer.index)
    for y in years:
        has = str(y) in ivs_years
        meta.append(dict(variable=name, domain="Social vulnerability", label=v["label"], year=y,
                         source=f"IPEA Atlas da Vulnerabilidade Social ({col})" if has else "",
                         note="" if has else "No municipal IVS for this census year (the 2022 IVS uses the PNAD "
                                             "Contínua: states and metropolitan regions only)."))

meta = summarise(layer, pd.DataFrame(meta), years)
layer.reset_index().to_csv(sm.output.layer, sep="\t", index=False, float_format="%.4g")
meta.to_csv(sm.output.variables, sep="\t", index=False, float_format="%.4g")
with pd.option_context("display.width", 200, "display.max_columns", 20):
    print(meta.drop(columns=["label", "source", "note", "domain"]).to_string(index=False), file=sys.stderr)
