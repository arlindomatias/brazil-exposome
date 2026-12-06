"""Exposome vs CHANGE of the outcomes over time instead of their final level (Snakemake script).

User request 2026-12-05: "avaliamos a mudança ao invés do estado final, mitigando efeitos regionais". Config
`outcomes.change`; exposures = the mapped variables (scripts/exposome/map_variables.py) of the exposome years of
`outcomes.exwas.exposome_years` (labels of results/exposome_census_mean.tsv: since 2026-12-06 the mean of the 2000 and
2010 censuses, user decision) with coverage >= `min_coverage`, log1p when |skewness| > `skew_log` and min >= 0, then
z-scored. Every model has a `baseline` version: without (no) and with
(yes) the initial level = log of the empirical-Bayes SMR of the initial change period (z), which absorbs the expected
convergence (registration catching up where the SMR started low) but carries regression to the mean. Config
`outcomes.change.baseline` lists the versions fitted (user decision 2026-12-05: only `no`).

Change between two periods: deaths of the final period O2 out of O1 + O2 (binomial GLM, municipalities with O1 + O2 >
0), offset log(E2 / E1), so exp(beta) = ratio of SMR_final / SMR_initial per SD of the exposure (E of each period from
that period's national rates: change relative to Brazil). Adjusted for the change in % ill-defined causes of all deaths
(z) and state fixed effects; cluster-robust SE by state.
(User decision 2026-12-06: only the change approach; the annual-trend conditional Poisson model was removed, see git
history before this date.)
Benjamini-Hochberg within approach x baseline x outcome x exposome year; marked = q < `outcomes.exwas.alpha` and RR >=
`mark_min_rr` or <= 1 / `mark_min_rr`.

Other outcome sources (SIH admissions, SINASC births) pass `params.settings` = dict(definitions = outcome names,
periods = the two change periods): the inputs then are their period observed / expected table, and `registry` is
their adjuster (columns year, mun, [outcome,] num, den: the adjuster is 100 x num / den of the municipality and period; e.g. all-cause SUS admissions O/E, % of births with an
unknown value). Without `params.settings` the settings of the source (params.source, scripts/outcomes/source.py) are used: deaths
(registry = % ill-defined) or SUS admissions (registry = all-cause admission O/E, periods of config `admissions.change`).

Output results/neurodegenerative_diseases/exwas_outcomes_change.tsv: approach, baseline, outcome, exposome_year, exposure, label, group,
transform, n (municipalities), cases (deaths), rr, rr_lo, rr_hi, p, q_bh, marked, baseline_rr (per SD of the initial
level, version yes), converged.
"""
import os
import sys
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as smapi
from scipy.stats import norm, skew
from statsmodels.stats.multitest import multipletests

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "exposome"))
from map_variables import map_variables  # noqa: E402
sys.path.insert(0, sm.scriptdir)
import source as src  # noqa: E402

warnings.simplefilter("ignore")
ocfg = src.load(sm)   # deaths, or SUS admissions (params.source; config `admissions` over `outcomes`)
UNIT = "cases" if getattr(sm.params, "settings", None) else ocfg["text"]["unit"]
ecfg, ccfg = ocfg["exwas"], ocfg["change"]
settings = getattr(sm.params, "settings", None) or {}
names = list(settings.get("definitions", ocfg["definitions"]))
(p1a, p1b), (p2a, p2b) = [(int(a), int(b)) for a, b in settings.get("periods", ccfg["periods"])]
P1, P2 = f"{p1a}-{p1b}", f"{p2a}-{p2b}"
mapped, group_of, short = map_variables(sm.config)

coords = pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str})
muns = pd.Index(coords["mun"])
uf = pd.Series(muns.str[:2], index=muns)
oe = pd.read_csv(sm.input.observed_expected, sep="\t", dtype={"mun": str}).rename(
    columns={"indicator": "outcome", "ratio_eb": "smr_eb", "sar_eb": "smr_eb"})
reg_all = pd.read_csv(sm.input.registry, sep="\t", dtype={"mun": str}).rename(
    columns={"deaths_all": "den", "deaths_ill_defined": "num",                     # deaths: % ill-defined
             "admissions_all_cause": "num", "expected_all_cause": "den"})          # admissions: all-cause O/E
long = pd.read_csv(sm.input.exposome, sep="\t", dtype={"mun": str, "year": str})   # year = label, e.g. 2000-2010


def z(x):
    return (x - x.mean()) / x.std()


def adjuster_change(reg):
    """Change of the adjuster (100 x num / den) between the two periods, per municipality."""
    def pct(a, b):
        r = reg[reg["year"].between(a, b)].groupby("mun")[["den", "num"]].sum().reindex(muns)
        return 100 * r["num"] / r["den"].where(r["den"] > 0)

    return pct(p2a, p2b) - pct(p1a, p1b)


if "outcome" not in reg_all.columns:
    d_ill = adjuster_change(reg_all)


def exposures(year):
    wide = long[long["year"] == year].pivot(index="mun", columns="variable", values="value").reindex(muns)
    cover = wide.notna().mean()
    out = {}
    for v in [v for v in mapped if v in wide.columns and cover[v] >= float(ecfg["min_coverage"])]:
        x = wide[v].astype(float)
        tr = "z"
        ok = x.dropna()
        if abs(skew(ok)) > float(ecfg["skew_log"]) and ok.min() >= 0:
            x, tr = np.log1p(x), "log1p, z"
        if x.std() > 0:
            out[v] = (z(x), tr)
    return out


def fit_change(y2, n, off, X, groups):
    """Binomial GLM of O2 / (O1 + O2) with offset log(E2 / E1); cluster-robust SE by state."""
    model = smapi.GLM(np.column_stack([y2, n - y2]), smapi.add_constant(X, has_constant="add"),
                      family=smapi.families.Binomial(), offset=off)
    r = model.fit(cov_type="cluster", cov_kwds={"groups": groups}, maxiter=200)
    return r.params, r.bse, bool(r.converged)


# Optional restriction to municipalities with good death registration (params.restrict = max % ill-defined, user
# request 2026-12-06 "restrição"): % of all deaths with an ill-defined cause (R00-R99) over the INITIAL change period,
# from input.quality (the death registry: year, mun, deaths_all, deaths_ill_defined), the same rule for every source.
restrict = getattr(sm.params, "restrict", None)
keep = pd.Series(True, index=muns)
if restrict is not None:
    q = pd.read_csv(sm.input.quality, sep="\t", dtype={"mun": str})
    q = q[q["year"].between(p1a, p1b)].groupby("mun")[["deaths_ill_defined", "deaths_all"]].sum().reindex(muns)
    pct = 100 * q["deaths_ill_defined"] / q["deaths_all"].where(q["deaths_all"] > 0)
    keep = pct < float(restrict)
    print(f"restricted to municipalities with < {restrict}% ill-defined deaths in {P1}: {int(keep.sum())} of "
          f"{len(muns)}; kept % by region " + ", ".join(
              f"{r} {v:.0f}" for r, v in (keep.groupby(uf.str[0].map(dict(zip("12345", ["N", "NE", "SE", "S", "CW"])))
                                                        .to_numpy()).mean() * 100).items()), file=sys.stderr)

rows = []
for name in names:
    if "outcome" in reg_all.columns:
        d_ill = adjuster_change(reg_all[reg_all["outcome"] == name])
    a = oe[(oe["outcome"] == name) & (oe["period"] == P1)].set_index("mun").reindex(muns)
    b = oe[(oe["outcome"] == name) & (oe["period"] == P2)].set_index("mun").reindex(muns)
    level = z(np.log(a["smr_eb"]))
    n12 = a["observed"] + b["observed"]
    base1 = (n12 > 0) & d_ill.notna() & (a["expected"] > 0) & (b["expected"] > 0) & keep
    print(f"{name}: change {P1} -> {P2}: {int(a['observed'].sum()):,} -> {int(b['observed'].sum()):,} {UNIT}, "
          f"{int(base1.sum())} municipalities; Spearman(log SMR change, initial level) "
          f"{np.log(b['smr_eb'] / a['smr_eb']).corr(level, method='spearman'):.2f}", file=sys.stderr)
    for year in [str(y) for y in ecfg["exposome_years"]]:
        for e, (x, tr) in exposures(year).items():
            for baseline in ccfg.get("baseline", ["no", "yes"]):
                idx = muns[base1 & x.notna()]
                X = pd.DataFrame({"exposure": x[idx], "d_ill": z(d_ill[idx])})
                if baseline == "yes":
                    X["level"] = level[idx]
                X = pd.concat([X, pd.get_dummies(uf[idx], prefix="uf", drop_first=True, dtype=float)], axis=1)
                X = X.loc[:, X.std() > 0]
                try:
                    prm, se, conv = fit_change(b.loc[idx, "observed"].to_numpy(), n12[idx].to_numpy(),
                                               np.log(b.loc[idx, "expected"] / a.loc[idx, "expected"]).to_numpy(),
                                               X, pd.factorize(uf[idx])[0])
                    bb, ss = prm["exposure"], se["exposure"]
                    rows.append(dict(approach="change", baseline=baseline, outcome=name, exposome_year=year,
                                     exposure=e, transform=tr, n=len(idx), cases=int(n12[idx].sum()),
                                     rr=np.exp(bb), rr_lo=np.exp(bb - 1.96 * ss), rr_hi=np.exp(bb + 1.96 * ss),
                                     p=2 * norm.sf(abs(bb / ss)),
                                     baseline_rr=np.exp(prm["level"]) if baseline == "yes" else np.nan,
                                     converged=conv and np.isfinite(ss)))
                except (np.linalg.LinAlgError, ValueError) as err:
                    print(f"  change {name} {year} {e} {baseline}: {err}", file=sys.stderr)
res = pd.DataFrame(rows)
res["label"] = res["exposure"].map(short)
res["group"] = res["exposure"].map(group_of)
res["q_bh"] = np.nan
for _, g in res.groupby(["approach", "baseline", "outcome", "exposome_year"]):
    g = g[g["converged"] & g["p"].notna()]
    if g.empty:   # no converged model (sparse outcome within one sex): q stays NaN, listed under NOT CONVERGED
        continue
    res.loc[g.index, "q_bh"] = multipletests(g["p"], method="fdr_bh")[1]
thr = float(ecfg["mark_min_rr"])
res["marked"] = (res["q_bh"] < float(ecfg["alpha"])) & ((res["rr"] >= thr) | (res["rr"] <= 1 / thr))
if not res["converged"].all():
    print("NOT CONVERGED:\n" + res.loc[~res["converged"], ["approach", "baseline", "outcome", "exposome_year",
                                                          "exposure"]].to_string(), file=sys.stderr)
for (ap, bl, o, y), g in res.groupby(["approach", "baseline", "outcome", "exposome_year"], sort=False):
    mk = g[g["marked"]].sort_values("rr")
    print(f"{ap} / level {bl} / {o} x {y}: q < {ecfg['alpha']} in {int((g['q_bh'] < float(ecfg['alpha'])).sum())} "
          f"of {len(g)}; marked {len(mk)}: " + "; ".join(f"{r.exposure} {r.rr:.2f}" for r in mk.itertuples())
          + (f" | level RR {g['baseline_rr'].median():.2f}" if bl == "yes" else ""), file=sys.stderr)
cols = ["approach", "baseline", "outcome", "exposome_year", "exposure", "label", "group", "transform", "n", "cases",
        "rr", "rr_lo", "rr_hi", "p", "q_bh", "marked", "baseline_rr", "converged"]
res[cols].to_csv(sm.output[0], sep="\t", index=False, float_format="%.5g")
