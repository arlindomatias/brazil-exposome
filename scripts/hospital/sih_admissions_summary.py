"""Yearly summary of the SIH admission tables (Snakemake script; one year read at a time).

Inputs: data/sih_admissions/<year>.tsv.gz (scripts/hospital/sih_admissions_year.py). Output
results/sih_admissions_summary.tsv: per year, admissions, in-hospital deaths, mean length of stay, % ICU, % with unknown
sex or age, % outside the IBGE mesh (after Federal District codes 53xxxx -> 530010), % with a main diagnosis that is
not an ICD-10 category, and admissions per ICD-10 chapter letter (A ... Z; O = pregnancy and childbirth).
"""
import sys

import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
muns = set(pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str})["mun"])
rows = []
for path in sm.input.years:
    t = pd.read_csv(path, sep="\t", dtype={"mun": str, "diagnosis": str, "age_group": "Int64"})
    t["mun"] = t["mun"].where(~t["mun"].str.startswith("53"), "530010")
    n = t["admissions"].sum()
    r = dict(year=int(t["year"].iloc[0]), admissions=n, deaths=t["deaths"].sum(),
             in_hospital_mortality_pct=100 * t["deaths"].sum() / n, mean_days=t["days"].sum() / n,
             icu_pct=100 * t["icu"].sum() / n, cost_million_brl=t["cost"].sum() / 1e6,
             sex_unknown_pct=100 * t.loc[t["sex"] == 0, "admissions"].sum() / n,
             age_unknown_pct=100 * t.loc[t["age_group"].isna(), "admissions"].sum() / n,
             outside_mesh_pct=100 * t.loc[~t["mun"].isin(muns), "admissions"].sum() / n,
             diagnosis_invalid_pct=100 * t.loc[~t["diagnosis"].fillna("").str.fullmatch(r"[A-Z]\d\d"),
                                               "admissions"].sum() / n)
    r |= t.groupby(t["diagnosis"].fillna("?").str[0])["admissions"].sum().add_prefix("chapter_").to_dict()
    rows.append(r)
    print({k: (round(v, 2) if isinstance(v, float) else v) for k, v in r.items() if not k.startswith("chapter_")},
          file=sys.stderr)
pd.DataFrame(rows).fillna(0).to_csv(sm.output[0], sep="\t", index=False, float_format="%.3f")
