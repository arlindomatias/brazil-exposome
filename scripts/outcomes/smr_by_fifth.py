"""Standardised mortality ratio of the outcomes by population-weighted fifths of municipal socioeconomic variables
(Snakemake script).

For each period of config `outcomes.gradient.pairs` (period -> census year of the exposome, at or before the start of
the period: the exposome PRECEDES the deaths) and each variable of `outcomes.gradient.variables` (results/exposome_long.tsv),
municipalities are ranked by the variable and cut into `groups` population-weighted groups (POPSVS population of the
census year; a municipality goes to the group where the midpoint of its cumulative population falls; group 1 = lowest
value of the variable). Brazil uses national cut points; each region its own (gradient inside the region).
SMR of a group = sum of observed / sum of expected deaths (data/neurodegenerative_diseases/outcome_observed_expected.tsv:
expected from the national sex x age rates of the period, so SMR 1 = Brazil), exact Poisson 95% CI. Registration
quality of the group: % of all deaths with an ill-defined cause (R00-R99) in the period.
Summary per period x variable x area x outcome: ratio of the SMR of the highest to the lowest group (log-normal CI, var
of log = 1/O1 + 1/O5), and the trend per group from a quasi-Poisson regression of the municipal observed deaths on the
group number (offset log expected), the same with the % ill-defined of the municipality as adjuster.
Municipalities without a value in the census year (installed later) are left out and counted in the log.
Source (params.source, scripts/outcomes/source.py): deaths, or SUS admissions (SAR; periods of config
`admissions.gradient.pairs`; the adjuster is the all-cause SUS admission O/E in %, columns all_cause_oe_*).
"""
import sys

import numpy as np
import pandas as pd
import statsmodels.api as smapi
from scipy import stats

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.scriptdir)
import source as src  # noqa: E402

ocfg = src.load(sm)
cfg = ocfg["gradient"]
k = int(cfg["groups"])
pairs = {str(p): int(y) for p, y in cfg["pairs"].items()}
variables = cfg["variables"]
regions = pd.read_csv(sm.input.regions, sep="\t", dtype={"uf": str}).set_index("uf")["region"]

oe = src.read(sm.input.observed_expected, ocfg, dtype={"mun": str})
oe = oe[oe["period"].isin(pairs)]
missing = set(pairs) - set(oe["period"])
if missing:
    raise ValueError(f"periods without observed/expected deaths: {sorted(missing)}")
expo = pd.read_csv(sm.input.exposome, sep="\t", dtype={"mun": str})
expo = expo[expo["variable"].isin(variables) & expo["year"].isin(set(pairs.values()))]
reg = src.read_adjuster(sm.input.registry)   # num / den: ill-defined / all deaths, or all-cause admissions O / E
pop = pd.concat([c[c["year"].isin(set(pairs.values()))].groupby(["year", "mun"])["population"].sum()
                 for c in pd.read_csv(sm.input.population, sep="\t", dtype={"mun": str}, chunksize=2_000_000)])
pop = pop.groupby(level=[0, 1]).sum().rename("population").reset_index()


def weighted_groups(value, population):
    """Population-weighted groups 1..k (1 = lowest value)."""
    order = np.argsort(value.to_numpy(), kind="stable")
    p = population.to_numpy()[order].astype(float)
    mid = (np.cumsum(p) - p / 2) / p.sum()
    g = np.empty(len(order), dtype=int)
    g[order] = np.minimum((mid * k).astype(int) + 1, k)
    return g


def exact_ci(o, e):
    lo = stats.chi2.ppf(0.025, 2 * o) / 2 / e if o > 0 else 0.0
    hi = stats.chi2.ppf(0.975, 2 * (o + 1)) / 2 / e
    return lo, hi


def trend(t, adjust):
    """Quasi-Poisson rate ratio per group step (municipal deaths, offset log expected)."""
    t = t[t["expected"] > 0]
    X = [np.ones(len(t)), t["group"].to_numpy(float)]
    if adjust:
        X.append(t["ill_defined_pct"].fillna(t["ill_defined_pct"].median()).to_numpy(float) / 10)
    r = smapi.GLM(t["observed"].to_numpy(float), np.column_stack(X), family=smapi.families.Poisson(),
                  offset=np.log(t["expected"].to_numpy(float))).fit(scale="X2")
    b, se = r.params[1], r.bse[1]
    return np.exp(b), np.exp(b - 1.96 * se), np.exp(b + 1.96 * se), r.pvalues[1]


groups_out, summary = [], []
for period, cyear in pairs.items():
    y0, y1 = (int(y) for y in period.split("-"))
    r = reg[reg["year"].between(y0, y1)].groupby("mun")[["num", "den"]].sum()
    ill = (100 * r["num"] / r["den"]).rename("ill_defined_pct")
    for var in variables:
        v = expo[(expo["variable"] == var) & (expo["year"] == cyear)][["mun", "value"]]
        m = pop[pop["year"] == cyear][["mun", "population"]].merge(v, on="mun", how="left")
        m["region"] = m["mun"].str[:2].map(regions)
        no_val = m[m["value"].isna()]
        m = m[m["value"].notna()].copy()
        print(f"{period} / {var} {cyear}: {len(m):,} municipalities; {len(no_val)} without a value "
              f"({int(no_val['population'].sum()):,} inhabitants) left out", file=sys.stderr)
        m["group_brazil"] = weighted_groups(m["value"], m["population"])
        for area in ["Brazil"] + list(dict.fromkeys(regions)):
            sub = m if area == "Brazil" else m[m["region"] == area].copy()
            sub = sub.assign(group=sub["group_brazil"] if area == "Brazil"
                             else weighted_groups(sub["value"], sub["population"]))
            sub = sub.merge(ill, left_on="mun", right_index=True, how="left")
            gstat = sub.groupby("group").agg(value_min=("value", "min"), value_max=("value", "max"),
                                            municipalities=("mun", "size"), population=("population", "sum"))
            gill = sub.merge(r, left_on="mun", right_index=True).groupby("group")[["num", "den"]].sum()
            gstat["ill_defined_pct"] = 100 * gill["num"] / gill["den"]
            for outcome, o in oe[oe["period"] == period].groupby("outcome", sort=False):
                t = sub.merge(o[["mun", "observed", "expected"]], on="mun")
                g = t.groupby("group")[["observed", "expected"]].sum().join(gstat)
                for gnum, row in g.iterrows():
                    lo, hi = exact_ci(row["observed"], row["expected"])
                    groups_out.append(dict(period=period, census_year=cyear, variable=var, area=area, outcome=outcome,
                                           group=gnum, value_min=row["value_min"], value_max=row["value_max"],
                                           municipalities=int(row["municipalities"]),
                                           population=int(row["population"]), observed=int(row["observed"]),
                                           expected=row["expected"], smr=row["observed"] / row["expected"],
                                           smr_lo=lo, smr_hi=hi, ill_defined_pct=row["ill_defined_pct"]))
                o1, ok = g.loc[1], g.loc[k]
                ratio = (ok["observed"] / ok["expected"]) / (o1["observed"] / o1["expected"])
                se = np.sqrt(1 / max(o1["observed"], 0.5) + 1 / max(ok["observed"], 0.5))
                tr, tr_adj = trend(t.assign(ill_defined_pct=t["mun"].map(ill)), False), trend(
                    t.assign(ill_defined_pct=t["mun"].map(ill)), True)
                summary.append(dict(period=period, census_year=cyear, variable=var, area=area, outcome=outcome,
                                    observed=int(g["observed"].sum()), ratio_top_bottom=ratio,
                                    ratio_lo=ratio * np.exp(-1.96 * se), ratio_hi=ratio * np.exp(1.96 * se),
                                    trend_rr=tr[0], trend_lo=tr[1], trend_hi=tr[2], trend_p=tr[3],
                                    trend_adj_rr=tr_adj[0], trend_adj_lo=tr_adj[1], trend_adj_hi=tr_adj[2],
                                    trend_adj_p=tr_adj[3],
                                    ill_defined_bottom=gstat.loc[1, "ill_defined_pct"],
                                    ill_defined_top=gstat.loc[k, "ill_defined_pct"]))
                if area == "Brazil":
                    s = summary[-1]
                    print(f"  {outcome}: {ocfg['text']['ratio']} by group " + " ".join(f"{x:.2f}" for x in g["observed"] / g["expected"])
                          + f"; top/bottom {ratio:.2f}; trend {tr[0]:.3f}, adjusted for {ocfg['text']['adjuster_short']} "
                          f"{tr_adj[0]:.3f}; {ocfg['text']['adjuster_short']} {s['ill_defined_bottom']:.1f} -> "
                          f"{s['ill_defined_top']:.1f}", file=sys.stderr)

src.write(pd.DataFrame(groups_out), sm.output.groups, ocfg, float_format="%.6g")
src.write(pd.DataFrame(summary), sm.output.summary, ocfg, float_format="%.6g")
