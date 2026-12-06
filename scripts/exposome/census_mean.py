"""Exposome averaged over census years, for the outcome analyses (Snakemake script).

User decision 2026-12-06: the outcome analyses use the mean of the 2000 and 2010 exposome instead of each census year
separately (the change ExWAS of deaths starts in 2000-2010). For every label of config `outcomes.exwas.exposome_means`
(label -> census years) and every variable x municipality: mean of the values of those years that are present. A
variable with a value in only one of the years (e.g. health supply, fire hotspots, pesticides: 2010 only) keeps that
value (my choice: otherwise every 2010-only variable would leave the analyses). The mean is taken on the raw scale;
the analyses transform and z-score afterwards.

Reads results/exposome_long.tsv (year, mun, variable, value). Writes results/exposome_census_mean.tsv
(year = label, mun, variable, value, n_years) and results/exposome_census_mean_variables.tsv (label, variable,
years with any value, municipalities with a value, of which from both years).
"""
import sys

import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
means = sm.config["outcomes"]["exwas"]["exposome_means"]
long = pd.read_csv(sm.input.exposome, sep="\t", dtype={"mun": str})

out, info = [], []
for label, years in means.items():
    years = [int(y) for y in years]
    t = long[long["year"].isin(years)].dropna(subset=["value"])
    g = t.groupby(["mun", "variable"])["value"].agg(["mean", "size"]).reset_index()
    out.append(pd.DataFrame({"year": label, "mun": g["mun"], "variable": g["variable"], "value": g["mean"],
                             "n_years": g["size"]}))
    present = t.groupby("variable")["year"].agg(lambda y: ",".join(map(str, sorted(y.unique()))))
    cnt = g.groupby("variable").agg(municipalities=("mun", "size"), from_all_years=("size", lambda s: int(
        (s == len(years)).sum())))
    info.append(cnt.join(present.rename("years_with_values")).reset_index().assign(label=label))
    print(f"{label} (mean of {years}): {g['variable'].nunique()} variables; "
          f"{int((cnt['from_all_years'] > 0).sum())} with values in every year, the rest from one year: "
          f"{sorted(cnt.index[cnt['from_all_years'] == 0])}", file=sys.stderr)

pd.concat(out).to_csv(sm.output.mean, sep="\t", index=False, float_format="%.6g")
pd.concat(info)[["label", "variable", "years_with_values", "municipalities", "from_all_years"]].to_csv(
    sm.output.variables, sep="\t", index=False)
