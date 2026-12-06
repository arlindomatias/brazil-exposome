"""In-hospital outcomes of the SUS admissions of each outcome (Snakemake script; admission-only extra).

The SIH records what happened during the stay, which the death certificates cannot: in-hospital deaths, length of
stay, ICU use and the amount paid. For every definition of `outcomes.definitions` with `codes` (main diagnosis, 3
characters) this writes, per period (`admissions.map_periods`) and per year, for Brazil and the regions:
admissions, in-hospital deaths, in-hospital mortality (%), mean length of stay (days), % with ICU days and the mean
amount paid (BRL, nominal). Crude values: not standardised for age or sex.
Reads data/sih_admissions/<year>.tsv.gz (year, mun, sex, age_group, diagnosis, admissions, deaths, days, icu, cost).
Output: results/neurodegenerative_diseases/admissions_hospital_outcomes.tsv
(scale = period | year, period, area, outcome, label, admissions, in_hospital_deaths, in_hospital_mortality_pct,
mean_days, icu_pct, mean_cost).
"""
import sys

import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
defs = {k: v for k, v in sm.config["outcomes"]["definitions"].items() if "codes" in v}
periods = [(int(a), int(b)) for a, b in sm.config["admissions"]["map_periods"]]
regions = pd.read_csv(sm.input.regions, sep="\t", dtype={"uf": str}).set_index("uf")["region"]
for name, o in defs.items():
    if any(len(c) != 3 for c in o["codes"]):
        raise ValueError(f"{name}: SIH tables keep 3-character diagnoses, codes {o['codes']}")
VALUES = ["admissions", "deaths", "days", "icu", "cost"]

parts = []
for path in sm.input.admissions:
    t = pd.read_csv(path, sep="\t", dtype={"mun": str, "diagnosis": str},
                    usecols=["year", "mun", "diagnosis"] + VALUES)
    rows = []
    for name, o in defs.items():
        s = t[t["diagnosis"].isin(o["codes"])]
        rows.append(s.assign(region=s["mun"].str[:2].map(regions)).groupby(["year", "region"])[VALUES].sum()
                    .reset_index().assign(outcome=name))
    parts.append(pd.concat(rows))
    print(f"{path}: {int(t['admissions'].sum()):,} admissions read", file=sys.stderr)
d = pd.concat(parts)
if d["region"].isna().any():
    print(f"admissions without a region (left out of the regions, kept in Brazil): "
          f"{int(d.loc[d['region'].isna(), 'admissions'].sum())}", file=sys.stderr)


def indicators(g):
    return pd.Series({"admissions": g["admissions"].sum(), "in_hospital_deaths": g["deaths"].sum(),
                      "in_hospital_mortality_pct": 100 * g["deaths"].sum() / g["admissions"].sum(),
                      "mean_days": g["days"].sum() / g["admissions"].sum(),
                      "icu_pct": 100 * g["icu"].sum() / g["admissions"].sum(),
                      "mean_cost": g["cost"].sum() / g["admissions"].sum()})


out = []
for scale in ("period", "year"):
    if scale == "period":
        spans = [(f"{a}-{b}", d[d["year"].between(a, b)]) for a, b in periods]
    else:
        spans = [(str(y), d[d["year"] == y]) for y in sorted(d["year"].unique())]
    for label, s in spans:
        brazil = s.groupby("outcome").apply(indicators, include_groups=False).reset_index().assign(area="Brazil")
        reg = (s.dropna(subset=["region"]).groupby(["outcome", "region"]).apply(indicators, include_groups=False)
               .reset_index().rename(columns={"region": "area"}))
        out.append(pd.concat([brazil, reg]).assign(scale=scale, period=label))
res = pd.concat(out)
res["label"] = res["outcome"].map({k: v["label"] for k, v in defs.items()})
res["outcome"] = pd.Categorical(res["outcome"], list(defs))
res = res.sort_values(["scale", "period", "outcome", "area"], kind="stable")
res[["scale", "period", "area", "outcome", "label", "admissions", "in_hospital_deaths", "in_hospital_mortality_pct",
     "mean_days", "icu_pct", "mean_cost"]].to_csv(sm.output[0], sep="\t", index=False, float_format="%.4g")
b = res[(res["scale"] == "period") & (res["area"] == "Brazil")]
print(b[["period", "outcome", "admissions", "in_hospital_mortality_pct", "mean_days", "icu_pct"]].to_string(),
      file=sys.stderr)
