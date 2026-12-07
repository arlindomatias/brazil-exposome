"""Death-certificate circumstances and lines of one DATASUS SIM year (Snakemake script).

User request 2026-12-06 ("busque os novos dados": certificate lines and place of death), to tell diagnosis and
certification from risk. Input: the national DOBR<year>.dbc (columns read with scripts/development/dbc_reader.py;
municipality, sex and age coding as scripts/mortality/sim_multiple_cause_by_municipality.py).

Groups of deaths: `all` (every death), `ill_defined` (underlying cause R00-R99) and each outcome of config
`outcomes.definitions` with `codes` (underlying cause, 3 characters).

Output 1, data/sim_certificate/<year>.tsv.gz (circumstances; one row per value of each variable, not their crossing):
year, mun, sex, age_group, group, variable, value, deaths. Variables (DATASUS codes kept as text; "" = blank):
- place = LOCOCOR (1 hospital, 2 other health facility, 3 home, 4 public road, 5 other, 6 indigenous village,
  9 unknown);
- certifier = ATESTANTE (1 attending physician, 2 substitute, 3 forensic institute IML, 4 death verification
  service SVO, 5 other; absent before 2006 -> "na");
- assisted = ASSISTMED (medical assistance during the illness: 1 yes, 2 no, 9 unknown);
- autopsy = NECROPSIA (1 yes, 2 no, 9 unknown).
Output 2, data/sim_certificate_lines/<year>.tsv.gz (certificate content, by state of residence): year, uf, outcome,
role, line, code, deaths, where
- role `underlying`: deaths whose underlying cause is the outcome; line = A, B, C, D (part I; A = immediate cause)
  or II (contributing), code = each 3-character code written on that line (a death counts once per code and line);
- role `mentioned`: deaths with an outcome code on any line but another underlying cause; line = "underlying",
  code = their underlying cause (3 characters).
The lines are blank in the files of the first years (empty table).
"""
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, f"{sm.scriptdir}/../development")
from dbc_reader import read_dbc  # noqa: E402

groups = sm.config["population"]["age_groups"]
width, top = int(groups["width"]), int(groups["top"])
year = int(sm.wildcards.year)
LINES = {"LINHAA": "A", "LINHAB": "B", "LINHAC": "C", "LINHAD": "D", "LINHAII": "II"}
VARS = {"LOCOCOR": "place", "ATESTANTE": "certifier", "ASSISTMED": "assisted", "NECROPSIA": "autopsy"}
base = ["CODMUNRES", "SEXO", "IDADE", "CAUSABAS"] + list(LINES)
try:
    d = read_dbc(sm.input.dbc, base + list(VARS))
except ValueError:   # ATESTANTE starts in 2006
    d = read_dbc(sm.input.dbc, base + [v for v in VARS if v != "ATESTANTE"])
    d["ATESTANTE"] = "na"

unit = d["IDADE"].str[:1]
value = pd.to_numeric(d["IDADE"].str[1:], errors="coerce")
valid = d["IDADE"].str.fullmatch(r"\d{3}")
age = pd.Series(np.nan, index=d.index)
age[valid & unit.isin(["0", "1", "2", "3"])] = 0
age[valid & (unit == "4")] = value
age[valid & (unit == "5")] = 100 + value
d["age_group"] = (np.minimum(age // width * width, top)).astype("Int64")
d["sex"] = d["SEXO"].where(d["SEXO"].isin(["1", "2"]), "0").astype(int)
mun = d["CODMUNRES"].str[:6]
for prefix, code in sm.config["sim"].get("recode_prefix", {}).items():
    mun = mun.where(~mun.str.startswith(prefix), code)
d["mun"] = mun
d["uf"] = mun.str[:2]
cause3 = d["CAUSABAS"].str[:3]
defs = {k: v for k, v in sm.config["outcomes"]["definitions"].items() if "codes" in v}
members = {"all": pd.Series(True, index=d.index), "ill_defined": cause3.str.startswith("R")}
members.update({k: cause3.isin(v["codes"]) for k, v in defs.items()})

# 1. circumstances
keys = ["mun", "sex", "age_group"]
frames = []
for g, m in members.items():
    s = d[m]
    for col, var in VARS.items():
        t = (s.assign(value=s[col]).groupby(keys + ["value"], dropna=False).size().rename("deaths").reset_index()
             .assign(year=year, group=g, variable=var))
        frames.append(t)
circ = pd.concat(frames)[["year", "mun", "sex", "age_group", "group", "variable", "value", "deaths"]]
circ.to_csv(sm.output.circumstances, sep="\t", index=False,
            compression={"method": "gzip", "compresslevel": 6, "mtime": 0})

# 2. certificate lines
codes_on = {}
for col, ln in LINES.items():   # "*I10X*F03X" -> {"I10", "F03"} per death
    codes_on[ln] = d[col].str.replace("*", " ", regex=False).str.split().apply(
        lambda xs: sorted({x[:3] for x in xs}) if isinstance(xs, list) else [])
anywhere = pd.Series([set().union(*[codes_on[ln][i] for ln in LINES.values()]) for i in d.index], index=d.index)
rows = []
for name, o in defs.items():
    cs = set(o["codes"])
    und = members[name]
    for ln in LINES.values():
        e = codes_on[ln][und].explode().dropna()
        if len(e):
            t = (pd.DataFrame({"uf": d.loc[e.index, "uf"], "code": e.values}).groupby(["uf", "code"]).size()
                 .rename("deaths").reset_index().assign(role="underlying", line=ln))
            rows.append(t.assign(outcome=name))
    ment = anywhere.apply(lambda s: bool(s & cs)) & ~und
    if ment.any():
        t = (pd.DataFrame({"uf": d.loc[ment, "uf"], "code": cause3[ment]}).groupby(["uf", "code"]).size()
             .rename("deaths").reset_index().assign(role="mentioned", line="underlying"))
        rows.append(t.assign(outcome=name))
    print(f"{year} {name}: underlying {int(und.sum()):,}; mentioned with another underlying cause "
          f"{int(ment.sum()):,}", file=sys.stderr)
COLS = ["year", "uf", "outcome", "role", "line", "code", "deaths"]
lines = pd.concat(rows).assign(year=year)[COLS] if rows else pd.DataFrame(columns=COLS)   # lines blank (1996-1997)
lines.to_csv(sm.output.lines, sep="\t", index=False, compression={"method": "gzip", "compresslevel": 6, "mtime": 0})
print(f"{year}: {len(d):,} deaths; place {d['LOCOCOR'].value_counts().to_dict()}; certifier "
      f"{d['ATESTANTE'].value_counts().to_dict()}", file=sys.stderr)
