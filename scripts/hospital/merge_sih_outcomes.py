"""All years of the SIH outcome series in two tables (Snakemake script): concatenation of the per-year files of
scripts/hospital/sih_outcomes_year.py -> data/<group>/admissions_multiple_cause.tsv.gz (year, mun, sex, age_group,
outcome, admissions, underlying = code in the main diagnosis) and data/<group>/admissions_state_sex_age.tsv.gz (year,
uf, sex, age_group up to 90+, series, admissions), with per-year summaries in the log."""
import sys

import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
gz = {"method": "gzip", "compresslevel": 6, "mtime": 0}
m = pd.concat([pd.read_csv(f, sep="\t", dtype={"mun": str, "age_group": "Int64"}) for f in sm.input.multiple])
m.to_csv(sm.output.multiple, sep="\t", index=False, compression=gz)
s = m.groupby(["outcome", "year"])[["admissions", "underlying"]].sum()
s["main_diagnosis_pct"] = (100 * s["underlying"] / s["admissions"]).round(1)
print(s.to_string(), file=sys.stderr)
u = pd.concat([pd.read_csv(f, sep="\t", dtype={"uf": str, "age_group": "Int64"}) for f in sm.input.state_age])
u.to_csv(sm.output.state_age, sep="\t", index=False, compression=gz)
print(u.groupby(["series", "year"])["admissions"].sum().unstack(0).to_string(), file=sys.stderr)
