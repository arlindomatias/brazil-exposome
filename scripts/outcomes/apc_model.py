"""Age-period-cohort (APC) models of the outcome death rates (Snakemake script).

Adapted from the archived cancer project (scripts/mortality/apc_model.py, commit 5b7073a). Lexis table per series x
area x sex (config `outcomes.apc`: `series`, `areas` for both sexes, `sexes` for Brazil): 5-year age groups from
`age_min` to `age_max` (closed groups only; the open group is left out), 5-year periods from `first_year` to
`last_year`; birth cohort labelled by its central year (period start - age start). Deaths from
data/neurodegenerative_diseases/deaths_state_sex_age.tsv.gz (SIM re-read with ages up to 90+; unknown age left out,
unknown sex counted in both sexes); population = IBGE projections, revision 2024, by state (POPSVS stops at 80+).

Poisson model with log(population) offset and over-dispersion (scale = Pearson chi2 / df):
log rate = mu + age_a + period_p + cohort_c, factors coded as dummies. The linear trends of age, period and cohort are
not separately identifiable (cohort = period - age): the design has one exact dependency, one column is dropped to fit
it, and only estimable functions are reported (Holford 1983; Rosenberg et al. 2014, NCI APC Web Tool):
- local drift of an age group: slope over the periods of its fitted log rate, as annual percent change;
- net drift: mean of the local drifts (overall annual percent change in the age range);
- period and cohort rate ratios: curvature (deviations from a linear trend) of the effects plus the net drift, relative
  to the middle period / cohort (NCI "period RR" / "cohort RR");
- longitudinal age curve (NCI): cross-sectional age curve of the middle period without the period and cohort
  curvature, plus the net drift along the cohort (rate a cohort would experience as it ages), per 100,000;
- tests: APC vs age-period model (cohort curvature) and vs age-cohort model (period curvature), F tests on the
  deviance with the APC scale.
95% CIs from the delta method. Outputs: apc_summary, apc_local_drifts, apc_period_rr, apc_cohort_rr, apc_age_curve.
Source (params.source, scripts/outcomes/source.py): deaths, or SUS admissions by state with ages to 90+
(data/<group>/admissions_state_sex_age.tsv.gz, scripts/hospital/sih_outcomes_year.py; years of config
`admissions.apc`); admission files are written with `admissions` in place of `deaths`.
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
UNIT = ocfg["text"]["unit"]
cfg = ocfg["apc"]
labels = {k: v["label"] for k, v in ocfg["definitions"].items()}
labels |= {k: v["label"] for k, v in ocfg["asr"]["reference"].items()}
regions = pd.read_csv(sm.input.regions, sep="\t", dtype={"uf": str}).set_index("uf")["region"]
ages = list(range(int(cfg["age_min"]), int(cfg["age_max"]) + 1, 5))
periods = list(range(int(cfg["first_year"]), int(cfg["last_year"]) - 3, 5))
P_END = periods[-1] + 4
if P_END != int(cfg["last_year"]):
    raise ValueError(f"{cfg['first_year']}-{cfg['last_year']} is not a whole number of 5-year periods")

dea = src.read(sm.input.events, ocfg, dtype={"uf": str, "age_group": "Int64"})
dea["region"] = dea["uf"].map(regions)
dea = dea[dea["year"].between(periods[0], P_END)]
pop = pd.read_csv(sm.input.population, sep="\t", dtype={"uf": str})
pop["region"] = pop["uf"].map(regions)
pop = pop[pop["year"].between(periods[0], P_END)]
if sorted(pop["year"].unique()) != list(range(periods[0], P_END + 1)):
    raise ValueError("population is missing years")
SEXES = {"all": None, "male": 1, "female": 2}


def lexis(series, area, sex):
    d = dea[dea["series"] == series]
    p = pop
    if area != "Brazil":
        d, p = d[d["region"] == area], p[p["region"] == area]
    if SEXES[sex] is not None:
        d, p = d[d["sex"] == SEXES[sex]], p[p["sex"] == SEXES[sex]]
    known = d[d["age_group"].notna()]
    coverage = known.loc[known["age_group"].between(ages[0], ages[-1]), "deaths"].sum() / known["deaths"].sum()
    d = known[known["age_group"].between(ages[0], ages[-1])]
    p = p[p["age_group"].between(ages[0], ages[-1])]
    d = d.assign(a=d["age_group"].astype(int), p=(d["year"] - periods[0]) // 5 * 5 + periods[0])
    p = p.assign(a=p["age_group"], p=(p["year"] - periods[0]) // 5 * 5 + periods[0])
    t = (p.groupby(["a", "p"])["population"].sum().to_frame()
         .join(d.groupby(["a", "p"])["deaths"].sum()).fillna(0).reset_index())
    t["c"] = t["p"] - t["a"]
    return t, coverage


def dummies(values, levels):
    return np.column_stack([(values == lv).astype(float) for lv in levels[1:]])


def fit(t, terms):
    A, Pp, C = sorted(t["a"].unique()), sorted(t["p"].unique()), sorted(t["c"].unique())
    cols, blocks, k = [np.ones(len(t))], {}, 1
    for name, vals, levels in [("a", t["a"], A), ("p", t["p"], Pp), ("c", t["c"], C)]:
        if name in terms:
            blocks[name] = (k, levels)
            cols.append(dummies(vals.to_numpy(), levels))
            k += len(levels) - 1
    X = np.column_stack(cols)
    # Fit on a full-rank design: drop the column that carries the exact dependency, put it back with coefficient 0
    # (one valid solution; estimable functions and their variances are the same for every solution).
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
    return res, X, blocks, beta, cov, null


def effect_matrix(blocks, name, k):
    """Rows: levels of factor `name`; maps beta -> effect vector (reference level = 0)."""
    start, levels = blocks[name]
    M = np.zeros((len(levels), k))
    for i in range(1, len(levels)):
        M[i, start + i - 1] = 1
    return M, levels


def detrend(M, n):
    """Deviations of the effects from their least-squares line over the level index."""
    x = np.arange(n, dtype=float)
    H = np.column_stack([np.ones_like(x), x])
    return (np.eye(n) - H @ np.linalg.pinv(H)) @ M


MIN_DEATHS = int(cfg.get("min_deaths", 0))
runs = [(s, a, "all") for s in cfg["series"] for a in cfg["areas"]]
runs += [(s, "Brazil", sex) for s in cfg["series"] for sex in cfg["sexes"]]
summary, local, cohort_rows, period_rows, age_rows = [], [], [], [], []
for series, area, sex in runs:
    key = dict(series=series, label=labels[series], area=area, sex=sex)
    t, coverage = lexis(series, area, sex)
    if t["deaths"].sum() < MIN_DEATHS:
        print(f"{series} / {area} / {sex}: {int(t['deaths'].sum())} {UNIT} < min_deaths {MIN_DEATHS}: skipped",
              file=sys.stderr)
        continue
    res, X, blocks, beta, cov, null = fit(t, "apc")
    if null.shape[0] != 1:
        raise ValueError(f"{key}: expected one dependency in the APC design, found {null.shape[0]}")
    k = X.shape[1]

    def est(L):
        if abs(float(L @ null[0])) > 1e-8 * max(1.0, np.abs(L).max()):
            raise ValueError(f"{key}: function not estimable")
        return float(L @ beta), float(np.sqrt(L @ cov @ L))

    Pp = sorted(t["p"].unique())
    pw = np.arange(len(Pp)) - (len(Pp) - 1) / 2
    pw = pw / (pw ** 2).sum()
    Ls = []
    for a in sorted(t["a"].unique()):
        rows = [int(np.flatnonzero((t["a"] == a) & (t["p"] == p))[0]) for p in Pp]
        L = (pw[:, None] * X[rows]).sum(0)
        Ls.append(L)
        v, se = est(L)
        local.append(key | dict(age_group=f"{a}-{a + 4}", age_start=a, local_drift=100 * np.expm1(v / 5),
                                lo=100 * np.expm1((v - 1.96 * se) / 5), hi=100 * np.expm1((v + 1.96 * se) / 5)))
    Lnd = np.mean(Ls, axis=0)
    nd, nd_se = est(Lnd)
    for name, out in [("c", cohort_rows), ("p", period_rows)]:
        M, levels = effect_matrix(blocks, name, k)
        D = detrend(M, len(levels))
        ref = len(levels) // 2
        for i, lv in enumerate(levels):
            v, se = est(D[i] - D[ref] + (i - ref) * Lnd)
            lab = {"cohort": int(lv)} if name == "c" else {"period": f"{int(lv)}-{int(lv) + 4}", "period_start": int(lv)}
            out.append(key | lab | dict(rr=np.exp(v), lo=np.exp(v - 1.96 * se), hi=np.exp(v + 1.96 * se),
                                        reference=i == ref))
    # longitudinal age curve of the reference cohort: intercept + age effect + reference cohort effect, with the
    # period and cohort linear trends shared out as the net drift (rate per 100,000 person-years)
    Ma, alev = effect_matrix(blocks, "a", k)
    Mc, clev = effect_matrix(blocks, "c", k)
    Mp, plev = effect_matrix(blocks, "p", k)
    ref_c, ref_p = len(clev) // 2, len(plev) // 2
    Dc, Dp = detrend(Mc, len(clev)), detrend(Mp, len(plev))
    # fitted log rate of age a in the middle period, minus period and cohort curvature, plus the net drift change
    # along the cohort: the NCI longitudinal age curve (rates the reference cohort would experience as it ages)
    mid = np.zeros(k)
    mid[0] = 1
    for i, a in enumerate(alev):
        c_index = clev.index(plev[ref_p] - a)
        L = mid + Ma[i] + Mp[ref_p] + Mc[c_index] - Dp[ref_p] - Dc[c_index] + ((a - alev[len(alev) // 2]) / 5) * Lnd
        v, se = est(L)
        age_rows.append(key | dict(age_group=f"{a}-{a + 4}", age_start=a, rate=1e5 * np.exp(v),
                                   lo=1e5 * np.exp(v - 1.96 * se), hi=1e5 * np.exp(v + 1.96 * se)))
    tests = {}
    for sub, name in [("ap", "cohort"), ("ac", "period")]:
        r0 = fit(t, sub)[0]
        ddf = r0.df_resid - res.df_resid
        F = (r0.deviance - res.deviance) / ddf / res.scale
        tests[f"p_{name}_curvature"] = stats.f.sf(F, ddf, res.df_resid)
    summary.append(key | dict(ages=f"{ages[0]}-{ages[-1] + 4}", periods=f"{periods[0]}-{P_END}",
                              deaths=int(t["deaths"].sum()), coverage_pct=100 * coverage,
                              n_cohorts=int(t["c"].nunique()), net_drift=100 * np.expm1(nd / 5),
                              net_drift_lo=100 * np.expm1((nd - 1.96 * nd_se) / 5),
                              net_drift_hi=100 * np.expm1((nd + 1.96 * nd_se) / 5), deviance=res.deviance,
                              df=res.df_resid, scale=res.scale, **tests))
    s = summary[-1]
    print(f"{series} / {area} / {sex}: {s['deaths']:,} {UNIT} ({s['coverage_pct']:.0f}% of known-age {UNIT}); net "
          f"drift {s['net_drift']:+.2f}%/yr; scale {s['scale']:.2f}; p cohort {s['p_cohort_curvature']:.3g}, "
          f"p period {s['p_period_curvature']:.3g}", file=sys.stderr)

src.write(pd.DataFrame(summary), sm.output.summary, ocfg, float_format="%.6g")
src.write(pd.DataFrame(local), sm.output.local, ocfg, float_format="%.4f")
src.write(pd.DataFrame(cohort_rows), sm.output.cohort, ocfg, float_format="%.4f")
src.write(pd.DataFrame(period_rows), sm.output.period, ocfg, float_format="%.4f")
src.write(pd.DataFrame(age_rows), sm.output.age, ocfg, float_format="%.4f")
