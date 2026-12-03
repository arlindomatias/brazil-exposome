"""Age-specific cancer death rates and their trends (Snakemake script).

Inputs: data/deaths_year_sex_age_site.tsv (5-year groups, 90 = 90+) and data/population_uf_sex_age.tsv
(single ages, 80 = 80+), Brazil, years of the population series. Age groups: config `age.groups` (lower
bounds; the last group is open). Series: config `asr.sites` with the sexes of the joinpoint analysis.

Trend per series x age group: Poisson regression of the yearly deaths on calendar year with
log(population) as offset, over-dispersion allowed (scale = Pearson chi2 / df, i.e. quasi-Poisson);
annual percent change APC = 100 (exp(slope) - 1) with 95% CI. Cells with fewer than `age.min_deaths`
deaths over the period get no estimate.
Writes results/age_specific_rates.tsv and results/age_specific_trends.tsv.
"""
import sys

import numpy as np
import pandas as pd
import statsmodels.api as smapi

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config
bounds = cfg["age"]["groups"]
labels = [f"{a}–{b - 1}" for a, b in zip(bounds[:-1], bounds[1:])] + [f"{bounds[-1]}+"]


def group(age):
    return pd.cut(age, bins=bounds + [np.inf], right=False, labels=labels)


dea = pd.read_csv(sm.input.deaths, sep="\t")
pop = pd.read_csv(sm.input.population, sep="\t")
first, last = int(pop["year"].min()), int(pop["year"].max())
dea = dea[dea["year"].between(first, last)]
dea["age_group"] = group(dea["age_start"])
pop["age_group"] = group(pop["age"])
popg = pop.groupby(["year", "sex", "age_group"], observed=True, as_index=False)["population"].sum()
popg = pd.concat([popg, popg.groupby(["year", "age_group"], observed=True, as_index=False)["population"].sum()
                  .assign(sex="all")])

sex_only = cfg["asr"].get("sex_only", {})
rate_rows, trend_rows = [], []
for label, codes in cfg["asr"]["sites"].items():
    sel = dea if codes == "ALL" else dea[dea["code"].isin(codes)]
    sexes = [sex_only[label]] if label in sex_only else (["all", "male", "female"] if codes == "ALL"
                                                          else ["male", "female"])
    for sex in sexes:
        s = sel if sex == "all" else sel[sel["sex"] == sex]
        s = s.groupby(["year", "age_group"], observed=True, as_index=False)["deaths"].sum()
        g = popg[popg["sex"] == sex].merge(s, on=["year", "age_group"], how="left").fillna({"deaths": 0})
        g["rate"] = 1e5 * g["deaths"] / g["population"]
        rate_rows.append(g.assign(site=label, sex=sex))
        for ag, h in g.groupby("age_group", observed=True):
            n = int(h["deaths"].sum())
            row = dict(site=label, sex=sex, age_group=ag, deaths=n, rate_first=h["rate"].iloc[0],
                       rate_last=h["rate"].iloc[-1], apc=np.nan, apc_lo=np.nan, apc_hi=np.nan, p_value=np.nan)
            if n >= cfg["age"]["min_deaths"]:
                X = smapi.add_constant(h["year"].to_numpy(float) - first)
                fit = smapi.GLM(h["deaths"].to_numpy(float), X, family=smapi.families.Poisson(),
                                offset=np.log(h["population"].to_numpy(float))).fit(scale="X2")
                b, se = fit.params[1], fit.bse[1]
                row.update(apc=100 * np.expm1(b), apc_lo=100 * np.expm1(b - 1.96 * se),
                           apc_hi=100 * np.expm1(b + 1.96 * se), p_value=fit.pvalues[1])
            trend_rows.append(row)

rates = pd.concat(rate_rows, ignore_index=True)
rates["deaths"] = rates["deaths"].astype(int)
rates[["site", "sex", "age_group", "year", "deaths", "population", "rate"]].to_csv(
    sm.output.rates, sep="\t", index=False, float_format="%.4f")
pd.DataFrame(trend_rows).to_csv(sm.output.trends, sep="\t", index=False, float_format="%.4f")
print(f"{len(trend_rows)} series x age groups, {first}-{last}", file=sys.stderr)
