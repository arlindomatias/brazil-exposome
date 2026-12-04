"""Age-period-cohort (APC) models of cancer death rates (Snakemake script).

Lexis table per series (every site of config `asr.sites` for each sex of `apc.sexes`; the sites of
`asr.sex_only` for their own sex only): 5-year age groups from `apc.age_min` to `apc.age_max`,
5-year periods from `apc.first_year`, Brazil; birth cohort labelled by its central year
(period start - age start). Poisson model with log(population) offset and over-dispersion (scale =
Pearson chi2 / df):  log rate = mu + age_a + period_p + cohort_c,  factors coded as dummies.

The linear trends of age, period and cohort are not separately identifiable (cohort = period - age), so
the design matrix has one exact dependency; the model is fitted with a pseudo-inverse and only estimable
functions are reported (Holford 1983; Rosenberg et al. 2014, the NCI APC Web Tool):
- local drift of age group a: slope of the fitted log rate over the periods in that age group, as an
  annual percent change;
- net drift: mean of the local drifts (the overall annual percent change in the age range);
- period and cohort rate ratios: the curvature (deviations from a linear trend) of the period or cohort
  effects plus the net drift, relative to the middle period or cohort (NCI "period RR" / "cohort RR");
- tests: APC vs age-period model (are there cohort effects beyond the drift?) and APC vs age-cohort model
  (period effects beyond the drift?), F tests on the deviance with the APC scale.
95% CIs from the delta method on the linear predictor. Writes results/apc_summary.tsv,
results/apc_local_drifts.tsv, results/apc_cohort_rr.tsv and results/apc_period_rr.tsv.
"""
import sys

import numpy as np
import pandas as pd
import statsmodels.api as smapi
from scipy import stats

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config["apc"]
codes_of = sm.config["asr"]["sites"]

dea = pd.read_csv(sm.input.deaths, sep="\t")
pop = pd.read_csv(sm.input.population, sep="\t")
ages = list(range(cfg["age_min"], cfg["age_max"] + 1, 5))
last_year = int(pop["year"].max())
periods = list(range(cfg["first_year"], last_year - 3, 5))   # complete 5-year periods only
P_END = periods[-1] + 4


def lexis(series):
    codes = codes_of[series["site"]]
    d = dea if codes == "ALL" else dea[dea["code"].isin(codes)]
    p = pop.copy()
    if series["sex"] != "all":
        d, p = d[d["sex"] == series["sex"]], p[p["sex"] == series["sex"]]
    d = d[d["year"].between(periods[0], P_END) & d["age_start"].between(ages[0], ages[-1])]
    p = p[p["year"].between(periods[0], P_END) & p["age"].between(ages[0], ages[-1] + 4)]
    d = d.assign(a=d["age_start"], p=(d["year"] - periods[0]) // 5 * 5 + periods[0])
    p = p.assign(a=p["age"] // 5 * 5, p=(p["year"] - periods[0]) // 5 * 5 + periods[0])
    t = (p.groupby(["a", "p"])["population"].sum().to_frame()
         .join(d.groupby(["a", "p"])["deaths"].sum()).fillna(0).reset_index())
    t["c"] = t["p"] - t["a"]
    return t


def dummies(values, levels):
    return np.column_stack([(values == lv).astype(float) for lv in levels[1:]])


def fit(t, terms):
    A, Pp, C = sorted(t["a"].unique()), sorted(t["p"].unique()), sorted(t["c"].unique())
    cols = [np.ones(len(t))]
    blocks = {}
    for name, vals, levels in [("a", t["a"], A), ("p", t["p"], Pp), ("c", t["c"], C)]:
        if name in terms:
            blocks[name] = (sum(c.shape[1] if c.ndim > 1 else 1 for c in cols), levels)
            cols.append(dummies(vals.to_numpy(), levels))
    X = np.column_stack(cols)
    # Fit on a full-rank design: drop the column that carries the exact dependency (if any), then put it
    # back with coefficient 0. This is one valid solution of the rank-deficient model; estimable
    # functions and their variances are the same for every solution.
    _, sv, vt = np.linalg.svd(X)
    null = vt[np.sum(sv > 1e-8 * sv[0]):]
    keep = np.ones(X.shape[1], bool)
    if len(null):
        keep[int(np.argmax(np.abs(null[0])))] = False
    res = smapi.GLM(t["deaths"].to_numpy(float), X[:, keep], family=smapi.families.Poisson(),
                    offset=np.log(t["population"].to_numpy(float))).fit(scale="X2")
    beta = np.zeros(X.shape[1])
    beta[keep] = res.params
    cov = np.zeros((X.shape[1], X.shape[1]))
    cov[np.ix_(keep, keep)] = res.cov_params()
    res.full_params, res.full_cov = beta, cov
    return res, X, blocks


def effect_matrix(blocks, name, k):
    """Rows: levels of factor `name`; maps beta -> effect vector (reference level = 0)."""
    start, levels = blocks[name]
    M = np.zeros((len(levels), k))
    for i in range(1, len(levels)):
        M[i, start + i - 1] = 1
    return M, levels


def detrend(M, levels):
    """Deviations of the effects from their least-squares line over the level index."""
    x = np.arange(len(levels), dtype=float)
    H = np.column_stack([np.ones_like(x), x])
    R = np.eye(len(x)) - H @ np.linalg.pinv(H)
    return R @ M


sex_only = sm.config["asr"].get("sex_only", {})
SERIES = [dict(site=site, sex=sex) for site in codes_of
          for sex in ([sex_only[site]] if site in sex_only else cfg["sexes"])]
summary, local, cohort_rows, period_rows = [], [], [], []
for s in SERIES:
    label = f"{s['site']}, {dict(all='both sexes', male='men', female='women')[s['sex']]}"
    t = lexis(s)
    res, X, blocks = fit(t, "apc")
    beta, cov, k = res.full_params, res.full_cov, X.shape[1]
    # null space of the design (the unidentifiable linear trend): every reported function must ignore it
    _, sv, vt = np.linalg.svd(X)
    null = vt[np.sum(sv > 1e-8 * sv[0]):]
    if null.shape[0] != 1:
        raise ValueError(f"{label}: expected one dependency in the APC design, found {null.shape[0]}")

    def est(L):
        if abs(float(L @ null[0])) > 1e-8 * max(1.0, np.abs(L).max()):
            raise ValueError(f"{label}: function not estimable")
        return float(L @ beta), float(np.sqrt(L @ cov @ L))
    # local drifts: slope over period (in 5-year steps) of the fitted log rate, per age group
    Pp = sorted(t["p"].unique())
    pw = (np.arange(len(Pp)) - (len(Pp) - 1) / 2)
    pw = pw / (pw ** 2).sum()
    Ls = []
    for a in sorted(t["a"].unique()):
        rows = [int(np.flatnonzero((t["a"] == a) & (t["p"] == p))[0]) for p in Pp]
        L = (pw[:, None] * X[rows]).sum(0)
        Ls.append(L)
        v, se = est(L)
        local.append(dict(series=label, age_group=f"{a}–{a + 4}", local_drift=100 * np.expm1(v / 5),
                          lo=100 * np.expm1((v - 1.96 * se) / 5), hi=100 * np.expm1((v + 1.96 * se) / 5)))
    Lnd = np.mean(Ls, axis=0)
    nd, nd_se = est(Lnd)
    # cohort and period rate ratios = curvature + net drift, relative to the middle level
    for name, out in [("c", cohort_rows), ("p", period_rows)]:
        M, levels = effect_matrix(blocks, name, k)
        D = detrend(M, levels)
        ref = len(levels) // 2
        for i, lv in enumerate(levels):
            L = D[i] - D[ref] + (i - ref) * Lnd
            v, se = est(L)
            out.append(dict(series=label, **{"cohort" if name == "c" else "period":
                                             int(lv) if name == "c" else f"{int(lv)}–{int(lv) + 4}"},
                            rr=np.exp(v), lo=np.exp(v - 1.96 * se), hi=np.exp(v + 1.96 * se),
                            reference=i == ref))
    # nested model tests (F test with the APC scale)
    tests = {}
    for sub, name in [("ap", "cohort"), ("ac", "period")]:
        r0, _, _ = fit(t, sub)
        ddf = r0.df_resid - res.df_resid
        F = (r0.deviance - res.deviance) / ddf / res.scale
        tests[f"p_{name}_curvature"] = stats.f.sf(F, ddf, res.df_resid)
    summary.append(dict(series=label, ages=f"{ages[0]}–{ages[-1] + 4}", periods=f"{periods[0]}–{P_END}",
                        deaths=int(t["deaths"].sum()), n_cohorts=int(t["c"].nunique()),
                        net_drift=100 * np.expm1(nd / 5), net_drift_lo=100 * np.expm1((nd - 1.96 * nd_se) / 5),
                        net_drift_hi=100 * np.expm1((nd + 1.96 * nd_se) / 5), deviance=res.deviance,
                        df=res.df_resid, scale=res.scale, **tests))
    print(f"{label}: net drift {summary[-1]['net_drift']:.2f}%/yr, scale {res.scale:.2f}, "
          f"p cohort {tests['p_cohort_curvature']:.3g}, p period {tests['p_period_curvature']:.3g}", file=sys.stderr)

pd.DataFrame(summary).to_csv(sm.output.summary, sep="\t", index=False, float_format="%.6g")
pd.DataFrame(local).to_csv(sm.output.local, sep="\t", index=False, float_format="%.4f")
pd.DataFrame(cohort_rows).to_csv(sm.output.cohort, sep="\t", index=False, float_format="%.4f")
pd.DataFrame(period_rows).to_csv(sm.output.period, sep="\t", index=False, float_format="%.4f")
