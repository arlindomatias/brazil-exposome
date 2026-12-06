"""Deaths of one DATASUS SIM year for each outcome series, by state of residence, sex and 5-year age group up to an
open group above 80 (Snakemake script).

The shared death table stops at 80+ (the POPSVS open group); age-period-cohort models need closed age groups above 80,
so this rule re-reads the national file. Series: every outcome of config `outcomes.definitions` (underlying cause
`codes`, 3 characters; or `source: any_mention` with `any` / `exclude_any` prefixes searched in the underlying cause and
every certificate line, as scripts/mortality/sim_multiple_cause_by_municipality.py) and every reference series of
config `outcomes.asr.reference` (underlying cause starting with one of `prefixes`).
Coding as scripts/mortality/sim_deaths_by_municipality.py: state = first 2 digits of CODMUNRES; sex 1/2 else 0; IDADE
units 0-3 -> 0 years, 4 -> years, 5 -> 100 + value, other -> unknown (empty age_group); groups of width
`outcomes.apc.age_groups.width` with open group `top`.
Output (temporary): year, uf, sex, age_group, series, deaths.
"""
import re
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, f"{sm.scriptdir}/../development")
from dbc_reader import read_dbc  # noqa: E402

cfg = sm.config["outcomes"]
groups = cfg["apc"]["age_groups"]
width, top = int(groups["width"]), int(groups["top"])
year = int(sm.wildcards.year)
LINES = ["LINHAA", "LINHAB", "LINHAC", "LINHAD", "LINHAII"]
any_mention = any(o.get("source") == "any_mention" for o in cfg["definitions"].values())
d = read_dbc(sm.input.dbc, ["CODMUNRES", "SEXO", "IDADE", "CAUSABAS"] + (LINES if any_mention else []))

unit = d["IDADE"].str[:1]
value = pd.to_numeric(d["IDADE"].str[1:], errors="coerce")
valid = d["IDADE"].str.fullmatch(r"\d{3}")
age = pd.Series(np.nan, index=d.index)
age[valid & unit.isin(["0", "1", "2", "3"])] = 0
age[valid & (unit == "4")] = value
age[valid & (unit == "5")] = 100 + value
age_group = (np.minimum(age // width * width, top)).astype("Int64")
sex = d["SEXO"].where(d["SEXO"].isin(["1", "2"]), "0").astype(int)
uf = d["CODMUNRES"].str[:2]
cause = d["CAUSABAS"].str[:3]
if any_mention:
    chain = "*" + d["CAUSABAS"]
    for c in LINES:   # every code is preceded by "*"; add it when a line starts without one
        col = d[c]
        chain = chain + col.where(col.str.startswith("*") | (col == ""), "*" + col)


def pattern(codes):
    return re.compile(r"\*(?:" + "|".join(re.escape(c) for c in codes) + ")")


masks = {}
for name, o in cfg["definitions"].items():
    if o.get("source", "underlying") == "underlying":
        masks[name] = cause.isin(o["codes"])
    else:
        hit = chain.str.contains(pattern(o["any"]))
        excl = chain.str.contains(pattern(o["exclude_any"])) if o.get("exclude_any") else False
        masks[name] = hit & ~excl
for name, r in cfg["asr"]["reference"].items():
    masks[name] = cause.str.startswith(tuple(r["prefixes"]))

frames = []
for name, m in masks.items():
    t = pd.DataFrame({"year": year, "uf": uf[m], "sex": sex[m], "age_group": age_group[m], "series": name})
    frames.append(t.groupby(["year", "uf", "sex", "age_group", "series"], dropna=False).size().rename("deaths")
                  .reset_index())
out = pd.concat(frames)
out.to_csv(sm.output[0], sep="\t", index=False, compression={"method": "gzip", "compresslevel": 6, "mtime": 0})
print(f"{year}: {len(d):,} deaths read; " + "; ".join(f"{n} {int(m.sum()):,} ({100 * (m & (age >= 80)).sum() / max(m.sum(), 1):.0f}% aged 80+, "
      f"{100 * (m & (age >= top)).sum() / max(m.sum(), 1):.0f}% {top}+)" for n, m in masks.items()), file=sys.stderr)
