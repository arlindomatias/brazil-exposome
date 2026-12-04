"""Age-standardised cancer death rate by municipal income group (Snakemake script).

Each map year (config `income.pairs`: ASR year -> census year of the income) is crossed with the mean
household income per capita of the municipality of residence. Municipalities are ranked by income and cut
into `income.groups` population-weighted groups (quintiles by default: each holds about the same share of
the population of the ASR year; a municipality is put in the group where the midpoint of its cumulative
population falls; group 1 = poorest). Brazil uses national cut points; each region uses its own, so the
regional rows measure the gradient inside the region, not the North/South divide.

The rate of a group is standardised by pooling: deaths and population of all its municipalities are summed
per 5-year age group, then the direct method with the standard of `asr` (as in municipality_asr.py),
Poisson 95% CI. Rate ratio richest / poorest group with a log-normal 95% CI.
Spearman correlations between municipal rate (raw and empirical Bayes) and income are also reported (all
municipalities and those with >= 50,000 inhabitants). Municipalities without income (created after the
census) are left out and counted.

Outputs: results/asr_by_income_group.tsv (year, area, group, income range, municipalities, population,
deaths, ASR and CI), results/asr_income_summary.tsv (rate ratio and correlations per year and area),
results/asr_income_municipality.tsv (municipal rate, income and national group, for the maps).
"""
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config["income"]
pairs = {int(k): int(v) for k, v in cfg["pairs"].items()}
n_groups = int(cfg["groups"])
BIG = 50_000

ages = pd.read_csv(sm.input.ages, sep="\t", dtype={"mun": str})
asr = pd.read_csv(sm.input.asr, sep="\t", dtype={"mun": str, "uf": str})
inc = pd.read_csv(sm.input.income, sep="\t", dtype={"mun": str})
ufs = pd.read_csv(sm.input.ufs, sep="\t", dtype={"uf": str})
std = pd.read_csv(sm.input.standard, sep="\t")
std["w"] = std["weight"] / std["weight"].sum()


def weighted_groups(income, population, k):
    """Population-weighted income groups 1..k (1 = lowest income)."""
    order = np.argsort(income.to_numpy(), kind="stable")
    pop = population.to_numpy()[order].astype(float)
    mid = (np.cumsum(pop) - pop / 2) / pop.sum()
    g = np.empty(len(order), dtype=int)
    g[order] = np.minimum((mid * k).astype(int) + 1, k)
    return g


def pooled_asr(d):
    """Direct ASR (per 100,000) and its variance from deaths/population summed by age group."""
    a = d.groupby("age_start", as_index=False)[["deaths", "population"]].sum().merge(std[["age_start", "w"]])
    rate = float((a["w"] * a["deaths"] / a["population"]).sum()) * 1e5
    var = float((a["w"] ** 2 * a["deaths"] / a["population"] ** 2).sum()) * 1e10
    return rate, var


groups, summary, muns = [], [], []
for year, inc_year in pairs.items():
    m = asr[asr["year"] == year].merge(ufs[["uf", "region"]], on="uf")
    i = inc[inc["year"] == inc_year][["mun", "income_mean"]]
    m = m.merge(i, on="mun", how="left")
    no_inc = m[m["income_mean"].isna()]
    m = m[m["income_mean"].notna()].copy()
    print(f"{year} (income {inc_year}): {len(m)} municipalities with income; {len(no_inc)} without "
          f"({int(no_inc['population'].sum()):,} inhabitants, {int(no_inc['deaths'].sum())} deaths) left out",
          file=sys.stderr)
    m["group_national"] = weighted_groups(m["income_mean"], m["population"], n_groups)
    a_year = ages[ages["year"] == year]
    for area in ["Brazil"] + list(ufs["region"].drop_duplicates()):
        sub = m if area == "Brazil" else m[m["region"] == area].copy()
        sub["group"] = (sub["group_national"] if area == "Brazil"
                        else weighted_groups(sub["income_mean"], sub["population"], n_groups))
        res = {}
        for gnum, gg in sub.groupby("group"):
            rate, var = pooled_asr(a_year[a_year["mun"].isin(gg["mun"])])
            se = np.sqrt(var)
            res[gnum] = (rate, var)
            groups.append(dict(year=year, income_year=inc_year, area=area, group=gnum,
                               income_min=gg["income_mean"].min(), income_max=gg["income_mean"].max(),
                               income_mean=np.average(gg["income_mean"], weights=gg["population"]),
                               municipalities=len(gg), population=int(gg["population"].sum()),
                               deaths=int(gg["deaths"].sum()), asr=rate,
                               asr_lo=max(rate - 1.96 * se, 0), asr_hi=rate + 1.96 * se))
        (r1, v1), (rk, vk) = res[1], res[n_groups]
        rr = rk / r1
        se_log = np.sqrt(vk / rk ** 2 + v1 / r1 ** 2)
        big = sub["population"] >= BIG
        summary.append(dict(year=year, income_year=inc_year, area=area, municipalities=len(sub),
                            rate_ratio_top_bottom=rr, rr_lo=rr * np.exp(-1.96 * se_log),
                            rr_hi=rr * np.exp(1.96 * se_log),
                            spearman_asr=spearmanr(sub["income_mean"], sub["asr"])[0],
                            spearman_asr_eb=spearmanr(sub["income_mean"], sub["asr_eb"])[0],
                            municipalities_50k=int(big.sum()),
                            spearman_asr_50k=spearmanr(sub.loc[big, "income_mean"], sub.loc[big, "asr"])[0]
                            if big.sum() > 10 else np.nan,
                            municipalities_without_income=int((no_inc["region"] == area).sum()
                                                              if area != "Brazil" else len(no_inc))))
    muns.append(m[["year", "mun", "uf", "region", "population", "deaths", "asr", "asr_eb", "income_mean",
                   "group_national"]].assign(income_year=inc_year))

g = pd.DataFrame(groups)
s = pd.DataFrame(summary)
g.to_csv(sm.output.groups, sep="\t", index=False, float_format="%.4f")
s.to_csv(sm.output.summary, sep="\t", index=False, float_format="%.4f")
pd.concat(muns, ignore_index=True).to_csv(sm.output.municipality, sep="\t", index=False, float_format="%.4f")
print(s.to_string(), file=sys.stderr)
