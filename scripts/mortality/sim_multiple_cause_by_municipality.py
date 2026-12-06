"""Deaths of one DATASUS SIM year with a given cause ANYWHERE on the death certificate, by municipality, sex and age
group (Snakemake script).

Outcomes: entries of config `outcomes.definitions` with `source: any_mention`. A death counts for an outcome when one of
the code prefixes in `any` appears in the underlying cause (CAUSABAS) or in any line of the certificate (LINHAA,
LINHAB, LINHAC, LINHAD = part I; LINHAII = part II; each line holds one or more 4-character ICD-10 codes, each preceded
by "*", e.g. "*I10X*F03X"), and none of the prefixes in `exclude_any` appears anywhere. Input: one national
DOBR<year>.dbc read with scripts/development/dbc_reader.py (only the columns needed). Municipality, sex and age coding
as scripts/mortality/sim_deaths_by_municipality.py (first 6 digits of CODMUNRES with config `sim.recode_prefix`; sex
1/2 else 0; IDADE units 0-3 -> 0 years, 4 -> years, 5 -> 100+; groups of config `population.age_groups`).

Output (temporary) data/neurodegenerative_diseases/sim_multiple_cause/<year>.tsv.gz: year, mun, sex, age_group, outcome, deaths, underlying
(deaths of the cell whose underlying cause itself matches `any`).
"""
import re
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
LINES = ["LINHAA", "LINHAB", "LINHAC", "LINHAD", "LINHAII"]
d = read_dbc(sm.input.dbc, ["CODMUNRES", "SEXO", "IDADE", "CAUSABAS"] + LINES)

unit = d["IDADE"].str[:1]
value = pd.to_numeric(d["IDADE"].str[1:], errors="coerce")
valid = d["IDADE"].str.fullmatch(r"\d{3}")
age = pd.Series(np.nan, index=d.index)
age[valid & unit.isin(["0", "1", "2", "3"])] = 0
age[valid & (unit == "4")] = value
age[valid & (unit == "5")] = 100 + value
age_group = (np.minimum(age // width * width, top)).astype("Int64")
sex = d["SEXO"].where(d["SEXO"].isin(["1", "2"]), "0").astype(int)
mun = d["CODMUNRES"].str[:6]
for prefix, code in sm.config["sim"].get("recode_prefix", {}).items():
    mun = mun.where(~mun.str.startswith(prefix), code)
chain = "*" + d["CAUSABAS"]
for c in LINES:   # every code is preceded by "*"; add it when a line starts without one
    col = d[c]
    chain = chain + col.where(col.str.startswith("*") | (col == ""), "*" + col)
under = "*" + d["CAUSABAS"]


def pattern(codes):
    return re.compile(r"\*(?:" + "|".join(re.escape(c) for c in codes) + ")")


frames = []
for name, o in sm.config["outcomes"]["definitions"].items():
    if o.get("source") != "any_mention":
        continue
    hit = chain.str.contains(pattern(o["any"]))
    excl = chain.str.contains(pattern(o["exclude_any"])) if o.get("exclude_any") else pd.Series(False, index=d.index)
    case = hit & ~excl
    und = case & under.str.contains(pattern(o["any"]))
    t = pd.DataFrame({"year": year, "mun": mun[case], "sex": sex[case], "age_group": age_group[case],
                      "outcome": name, "underlying": und[case].astype(int)})
    out = (t.groupby(["year", "mun", "sex", "age_group", "outcome"], dropna=False)
           .agg(deaths=("underlying", "size"), underlying=("underlying", "sum")).reset_index())
    frames.append(out)
    print(f"{year} {name}: {int(hit.sum()):,} deaths mention {o['any']}; {int((hit & excl).sum()):,} also mention "
          f"{o.get('exclude_any')} (left out); counted {int(case.sum()):,}, of which underlying cause {int(und.sum()):,}"
          f" ({100 * und.sum() / max(case.sum(), 1):.0f}%)", file=sys.stderr)
pd.concat(frames).to_csv(sm.output[0], sep="\t", index=False,
                         compression={"method": "gzip", "compresslevel": 6, "mtime": 0})
print(f"{year}: {len(d):,} deaths read; lines blank in {(d[LINES] == '').all(axis=1).mean() * 100:.1f}%",
      file=sys.stderr)
