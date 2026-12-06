"""Exposome vs CHANGE of the outcomes over time instead of their final level (Snakemake script).

User request 2026-12-05: "avaliamos a mudança ao invés do estado final, mitigando efeitos regionais". Two approaches,
config `outcomes.change`; exposures = the mapped variables (scripts/exposome/map_variables.py) of the exposome years of
`outcomes.exwas.exposome_years` with coverage >= `min_coverage`, log1p when |skewness| > `skew_log` and min >= 0, then
z-scored. Every model has a `baseline` version: without (no) and with
(yes) the initial level = log of the empirical-Bayes SMR of the initial change period (z), which absorbs the expected
convergence (registration catching up where the SMR started low) but carries regression to the mean. Config
`outcomes.change.baseline` lists the versions fitted (user decision 2026-12-05: only `no`).

1. change: deaths of the final period O2 out of O1 + O2 (binomial GLM, municipalities with O1 + O2 > 0), offset
   log(E2 / E1), so exp(beta) = ratio of SMR_final / SMR_initial per SD of the exposure (E of each period from that
   period's national rates: change relative to Brazil). Adjusted for the change in % ill-defined causes of all deaths
   (z) and state fixed effects; cluster-robust SE by state.
2. trend: annual deaths 2000-2024 (data/neurodegenerative_diseases/outcome_observed_expected_annual.tsv.gz, E from each year's national rates).
   Conditional Poisson with municipality fixed effects (multinomial likelihood of each municipality's deaths over the
   years, municipalities with >= 1 death), log mu_it = log E_it + a_i + sum_s state_s x t + g t x_i + c ill_it, with
   t = (year - mean year) / `trend_unit`. exp(g) = ratio of the SMR change over `trend_unit` years per SD of the
   exposure. ill_it = % ill-defined causes of the municipality-year (z; years without any death take the municipality's
   mean). Newton-Raphson; cluster-robust (sandwich) SE by state with G / (G - 1).
Benjamini-Hochberg within approach x baseline x outcome x exposome year; marked = q < `outcomes.exwas.alpha` and RR >=
`mark_min_rr` or <= 1 / `mark_min_rr`.

Other outcome sources (SIH admissions, SINASC births) pass `params.settings` = dict(definitions = outcome names,
periods = the two change periods, annual = [first, last] year of the trend): the inputs then are their period and
annual observed / expected tables, and `registry` is their adjuster (columns year, mun, [outcome,] num, den: the
adjuster is 100 x num / den of the municipality, period or year; e.g. all-cause SUS admissions O/E, % of births with an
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
y0, y1 = (int(y) for y in settings.get("annual", ccfg["annual"]))
unit = float(ccfg["trend_unit"])
mapped, group_of, short = map_variables(sm.config)

coords = pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str})
muns = pd.Index(coords["mun"])
uf = pd.Series(muns.str[:2], index=muns)
oe = pd.read_csv(sm.input.observed_expected, sep="\t", dtype={"mun": str}).rename(
    columns={"indicator": "outcome", "ratio_eb": "smr_eb", "sar_eb": "smr_eb"})
ann = pd.read_csv(sm.input.annual, sep="\t", dtype={"mun": str})
ann = ann[ann["year"].between(y0, y1)]
reg_all = pd.read_csv(sm.input.registry, sep="\t", dtype={"mun": str}).rename(
    columns={"deaths_all": "den", "deaths_ill_defined": "num",                     # deaths: % ill-defined
             "admissions_all_cause": "num", "expected_all_cause": "den"})          # admissions: all-cause O/E
long = pd.read_csv(sm.input.exposome, sep="\t", dtype={"mun": str})


def z(x):
    return (x - x.mean()) / x.std()


def adjusters(reg):
    """Change of the adjuster between the two periods, and its annual values (z; missing years -> municipality mean)."""
    def pct(a, b):
        r = reg[reg["year"].between(a, b)].groupby("mun")[["den", "num"]].sum().reindex(muns)
        return 100 * r["num"] / r["den"].where(r["den"] > 0)

    d = pct(p2a, p2b) - pct(p1a, p1b)
    y = reg[reg["year"].between(y0, y1)].assign(
        pct=lambda t: 100 * t["num"] / t["den"].where(t["den"] > 0)).pivot(
        index="mun", columns="year", values="pct").reindex(muns)
    y = y.apply(lambda r: r.fillna(r.mean()), axis=1).fillna(y.stack().mean())
    return d, (y - y.stack().mean()) / y.stack().std()


if "outcome" not in reg_all.columns:
    d_ill, ill_y = adjusters(reg_all)
years = np.arange(y0, y1 + 1)
t = (years - years.mean()) / unit
states = sorted(uf.unique())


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


def fit_trend(Y, E, Z, groups, max_iter=50, tol=1e-9):
    """Conditional (fixed-effects) Poisson: Y, E (I x T), Z (I x T x K). Returns theta, cluster-robust SE, converged."""
    I, T, K = Z.shape
    n = Y.sum(axis=1)
    logE = np.log(np.where(E > 0, E, 1e-300))
    Zf = Z.reshape(I * T, K)

    def parts(theta):
        eta = logE + (Zf @ theta).reshape(I, T)
        eta -= eta.max(axis=1, keepdims=True)
        w = np.exp(eta) * (E > 0)
        p = w / w.sum(axis=1, keepdims=True)
        m = np.einsum("it,itk->ik", p, Z, optimize=True)
        score_i = np.einsum("it,itk->ik", Y - n[:, None] * p, Z, optimize=True)
        np_ = (n[:, None] * p).ravel()
        H = Zf.T @ (Zf * np_[:, None]) - m.T @ (m * n[:, None])
        return score_i, H

    theta = np.zeros(K)
    conv = False
    for _ in range(max_iter):
        score_i, H = parts(theta)
        step = np.linalg.solve(H, score_i.sum(axis=0))
        theta += step
        if np.max(np.abs(step)) < tol:
            conv = True
            break
    score_i, H = parts(theta)
    S = pd.DataFrame(score_i).groupby(groups).sum().to_numpy()
    G = S.shape[0]
    Hi = np.linalg.pinv(H)
    V = Hi @ (S.T @ S) @ Hi * G / (G - 1)
    return theta, np.sqrt(np.diag(V)), conv


def identifiable(idx, Ya):
    """Municipalities of the trend model, without the states whose events all fall in one year: their state trend
    would go to +/- infinity (singular Hessian; seen for sparse admission outcomes within one sex). Such
    municipalities carry no information on the exposure in the limit, so leaving them out is the limit model."""
    years_with = (Ya.loc[idx] > 0).groupby(uf[idx].to_numpy()).any().sum(axis=1)
    bad = set(years_with.index[years_with < 2])
    if bad:
        dropped.update(bad)
        idx = idx[~uf[idx].isin(bad).to_numpy()]
    return idx


rows, dropped = [], set()
for name in names:
    if "outcome" in reg_all.columns:
        d_ill, ill_y = adjusters(reg_all[reg_all["outcome"] == name])
    a = oe[(oe["outcome"] == name) & (oe["period"] == P1)].set_index("mun").reindex(muns)
    b = oe[(oe["outcome"] == name) & (oe["period"] == P2)].set_index("mun").reindex(muns)
    level = z(np.log(a["smr_eb"]))
    # approach 1 data
    n12 = a["observed"] + b["observed"]
    base1 = (n12 > 0) & d_ill.notna() & (a["expected"] > 0) & (b["expected"] > 0)
    # approach 2 data (municipalities with >= 1 death over the years)
    Ya = ann[ann["outcome"] == name].pivot(index="mun", columns="year", values="observed").reindex(muns).fillna(0)
    Ea = ann[ann["outcome"] == name].pivot(index="mun", columns="year", values="expected").reindex(muns).fillna(0)
    base2 = Ya.sum(axis=1) > 0
    print(f"{name}: change {P1} -> {P2}: {int(a['observed'].sum()):,} -> {int(b['observed'].sum()):,} {UNIT}, "
          f"{int(base1.sum())} municipalities; trend {y0}-{y1}: {int(Ya.to_numpy().sum()):,} {UNIT}, "
          f"{int(base2.sum())} municipalities; Spearman(log SMR change, initial level) "
          f"{np.log(b['smr_eb'] / a['smr_eb']).corr(level, method='spearman'):.2f}", file=sys.stderr)
    for year in [int(y) for y in ecfg["exposome_years"]]:
        for e, (x, tr) in exposures(year).items():
            for baseline in ccfg.get("baseline", ["no", "yes"]):
                # approach 1: change between the two periods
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
                # approach 2: annual trend
                idx = identifiable(muns[base2 & x.notna()], Ya)
                comps = [t[None, :] * x[idx].to_numpy()[:, None], ill_y.loc[idx].to_numpy()]
                if baseline == "yes":
                    comps.append(t[None, :] * level[idx].to_numpy()[:, None])
                st = uf[idx].to_numpy()
                comps += [t[None, :] * (st == s)[:, None] for s in states if (st == s).any()]
                Z = np.stack([np.asarray(c, float) for c in comps], axis=2)
                try:
                    th, se, conv = fit_trend(Ya.loc[idx].to_numpy(), Ea.loc[idx].to_numpy(), Z, st)
                    rows.append(dict(approach="trend", baseline=baseline, outcome=name, exposome_year=year,
                                     exposure=e, transform=tr, n=len(idx), cases=int(Ya.loc[idx].to_numpy().sum()),
                                     rr=np.exp(th[0]), rr_lo=np.exp(th[0] - 1.96 * se[0]),
                                     rr_hi=np.exp(th[0] + 1.96 * se[0]), p=2 * norm.sf(abs(th[0] / se[0])),
                                     baseline_rr=np.exp(th[2]) if baseline == "yes" else np.nan,
                                     converged=conv and np.isfinite(se[0])))
                except np.linalg.LinAlgError as err:
                    print(f"  trend {name} {year} {e} {baseline}: {err}", file=sys.stderr)

if dropped:
    print(f"trend models without the states whose events all fall in one year: {sorted(dropped)}", file=sys.stderr)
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
