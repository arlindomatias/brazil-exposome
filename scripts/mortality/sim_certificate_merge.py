"""Merge the yearly death-certificate tables (scripts/mortality/sim_certificate_by_municipality.py) (Snakemake script).

Outputs: data/neurodegenerative_diseases/sim_certificate.tsv.gz and sim_certificate_lines.tsv.gz (all years, same
columns as the yearly tables) and results/neurodegenerative_diseases/sim_certificate_summary.tsv (Brazil: year,
group, variable, value, deaths, pct of the group's deaths of the year; certifier "na" = before the field existed).
"""
import sys

import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
GZ = {"method": "gzip", "compresslevel": 6, "mtime": 0}
circ = pd.concat(pd.read_csv(f, sep="\t", dtype={"mun": str, "value": str}, keep_default_na=False,
                             na_values={"age_group": [""]}) for f in sm.input.circumstances)
circ.to_csv(sm.output.circumstances, sep="\t", index=False, compression=GZ)
lines = pd.concat(pd.read_csv(f, sep="\t", dtype={"uf": str, "code": str}) for f in sm.input.lines)
lines.to_csv(sm.output.lines, sep="\t", index=False, compression=GZ)
s = circ.groupby(["year", "group", "variable", "value"])["deaths"].sum().reset_index()
s["pct"] = 100 * s["deaths"] / s.groupby(["year", "group", "variable"])["deaths"].transform("sum")
s.to_csv(sm.output.summary, sep="\t", index=False, float_format="%.4g")
for g in ["all", "dementia", "alzheimer"]:
    t = s[(s["group"] == g) & (s["variable"] == "place") & (s["value"] == "3")].set_index("year")["pct"]
    print(f"{g}: % at home {t.iloc[0]:.1f} ({t.index[0]}) -> {t.iloc[-1]:.1f} ({t.index[-1]})", file=sys.stderr)
