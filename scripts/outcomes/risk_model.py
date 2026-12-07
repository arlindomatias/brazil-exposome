"""Person-level risk of dying from a neurodegenerative disease, predicted from age, sex and the exposome of the
municipality of residence (Snakemake script).

User request 2026-12-07 ("modelo de predição a nível de pessoa baseado no exposoma do município de moradia fornecendo
a probabilidade de morte por cada doença neurodegenerativa"). Scope agreed with the user: dementia, Alzheimer disease
and Parkinson disease; age, sex and exposome only.

What is predicted: the probability that the disease is RECORDED as the underlying cause of death. Certification of
dementia follows access to diagnosis (see the diagnosis analyses), so a lower predicted risk in a poorer municipality
is under-recording as much as lower risk.

Model. A Poisson model on municipality x sex x 5-year age cells has the same likelihood as a model of persons with
those covariates. Deaths of cause d in a cell ~ Poisson(E x RR), E = national sex x age rate of the period x
person-years (POPSVS; ages `min_age`+, last group 80+), log RR = linear predictor of the municipality. Cells are summed
to municipality x sex x age band (< 80, 80+) before fitting (identical likelihood for these predictors). Predictor sets:
- age_sex: RR = 1 (national rates; the reference every other model is compared with);
- state: state fixed effects (geography without the exposome);
- exposome: the mapped exposome variables (mean of the 2000 and 2010 censuses, results/exposome_census_mean.tsv;
  coverage >= outcomes.exwas.min_coverage, log1p when |skew| > skew_log, z-scored, missing = mean), unpenalised
  (~5,500 municipalities, ~40 variables);
- exposome_state: both;
- exposome_interactions: exposome + exposome x woman + exposome x age 80+ (non-proportional effects).
The same models are fitted to deaths from ALL causes: the competing risk.

Validation (period `fit_period`): in sample; `folds`-fold cross-validation by municipality; leave one state out
(models without state effects); temporal = municipal RR estimated on `train_period`, applied to the national rates of
`fit_period` (does the geography of risk carry over?). Measures on the person-years of the evaluated cells:
- auc: probability that a person-year ending in death from d had a higher predicted risk than one that did not
  (grouped Mann-Whitney over the cells);
- auc_within: the same within sex x age strata (weighted by cases x non-cases): what the municipality adds among
  people of the same age and sex; 0.5 for age_sex;
- deviance_explained: 1 - Poisson deviance(model) / deviance(age_sex) of the municipal totals;
- oe: observed / predicted deaths; calibration_slope: Poisson slope of the observed municipal totals on the predicted
  log RR (1 = right spread, < 1 = predictions too extreme).

Risks (model `risk_model`, fitted on every municipality in `fit_period`): cause-specific and all-cause rates per
municipality x sex x age = national rate x predicted RR, turned into probabilities with a period life table with
competing risks (constant rates in each 5-year group; in the open 80+ group everyone dies and the share from d is
rate_d / rate_all): lifetime risk and `horizon`-year risk from each start age in `start_ages`. They are period
(synthetic cohort) probabilities: today's rates held constant for the rest of life.

Outputs: results/<group>/risk_model_performance.tsv, risk_model_calibration.tsv (deciles of predicted RR,
cross-validated), risk_model_coefficients.tsv (mutually adjusted RR per SD, SE clustered by state; collinear, read
with care), risk_model_percentiles.tsv (risks at the percentiles of the municipal RR), risk_model_municipality.tsv
(risks at `map_age`) and data/<group>/risk_model_municipality.tsv.gz (every start age).
"""
import os
import sys

import numpy as np
import pandas as pd
import statsmodels.api as sm_api
from scipy.stats import skew

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "exposome"))
from map_variables import map_variables  # noqa: E402

ocfg = sm.config["outcomes"]
pcfg = ocfg["prediction"]
defs = ocfg["definitions"]
OUTCOMES = list(pcfg["outcomes"])
ALL = "all_causes"
FIT = tuple(int(v) for v in pcfg["fit_period"])
TRAIN = tuple(int(v) for v in pcfg["train_period"])
PERIODS = {"fit": FIT, "train": TRAIN}
MIN_AGE, LAST = int(pcfg["min_age"]), 80
AGES = list(range(MIN_AGE, LAST + 1, 5))
START = [int(a) for a in pcfg["start_ages"]]
HORIZON = int(pcfg["horizon"])
rng = np.random.default_rng(int(pcfg["seed"]))
log = lambda *a: print(*a, file=sys.stderr, flush=True)  # noqa: E731

muns = pd.Index(pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str})["mun"])
codes = {o: set(defs[o]["codes"]) for o in OUTCOMES}

# ---- deaths and person-years by period x municipality x sex x age group -------------------------------------------
y0, y1 = min(p[0] for p in PERIODS.values()), max(p[1] for p in PERIODS.values())
parts = []
for ch in pd.read_csv(sm.input.deaths, sep="\t", dtype={"mun": str, "cause": str}, chunksize=2_000_000):
    ch = ch[ch["year"].between(y0, y1) & ch["sex"].isin([1, 2]) & (ch["age_group"] >= MIN_AGE) & ch["mun"].isin(muns)]
    if ch.empty:
        continue
    ch = ch.assign(age=np.minimum(ch["age_group"], LAST).astype(int))
    for o in OUTCOMES:
        ch[o] = ch["deaths"].where(ch["cause"].isin(codes[o]), 0)
    ch = ch.rename(columns={"deaths": ALL})
    parts.append(ch.groupby(["year", "mun", "sex", "age"])[[ALL] + OUTCOMES].sum())
dth = pd.concat(parts).groupby(level=[0, 1, 2, 3]).sum().reset_index()
del parts
pop = pd.read_csv(sm.input.population, sep="\t", dtype={"mun": str})
pop = pop[pop["year"].between(y0, y1) & (pop["age_group"] >= MIN_AGE) & pop["mun"].isin(muns)]
pop = pop.assign(age=np.minimum(pop["age_group"], LAST).astype(int))
SERIES = OUTCOMES + [ALL]
KEY = ["mun", "sex", "age"]
cells = {}
for name, (a, b) in PERIODS.items():
    d = dth[dth["year"].between(a, b)].groupby(KEY)[SERIES].sum()
    p = pop[pop["year"].between(a, b)].groupby(KEY)["population"].sum()
    c = pd.concat([p, d], axis=1).fillna(0)
    c = c[c["population"] > 0].reset_index()
    nat = c.groupby(["sex", "age"])[SERIES + ["population"]].sum()
    for s in SERIES:   # expected from the national sex x age rates of the period
        rate = (nat[s] / nat["population"]).rename("r")
        c["E_" + s] = c["population"] * c.set_index(["sex", "age"]).index.map(rate).to_numpy()
    cells[name] = c
    log(f"{name} {a}-{b}: {len(c):,} cells, person-years {c['population'].sum():,.0f}; deaths "
        + ", ".join(f"{s} {int(c[s].sum()):,}" for s in SERIES))
del dth, pop
nat_fit = cells["fit"].groupby(["sex", "age"])[SERIES + ["population"]].sum()

# ---- exposome ------------------------------------------------------------------------------------------------------
ecfg = ocfg["exwas"]
mapped, group_of, short = map_variables(sm.config)
long = pd.read_csv(sm.input.exposome, sep="\t", dtype={"mun": str, "year": str})
wide = long[long["year"] == str(ecfg["exposome_years"][0])].pivot(index="mun", columns="variable", values="value")
wide = wide.reindex(muns)
cover = wide.notna().mean()
X, transform = {}, {}
for v in [v for v in mapped if v in wide.columns and cover[v] >= float(ecfg["min_coverage"])]:
    raw = wide[v].astype(float)
    ok = raw.dropna()
    x, tr = raw, "z"
    if abs(skew(ok)) > float(ecfg["skew_log"]) and ok.min() >= 0:
        x, tr = np.log1p(raw), "log1p, z"
    if x.std() > 0:
        X[v] = ((x - x.mean()) / x.std()).fillna(0.0)
        transform[v] = tr
X = pd.DataFrame(X)
EXPO = list(X.columns)
uf = pd.Series(muns.str[:2], index=muns)
UF = pd.get_dummies(uf, prefix="uf", dtype=float)
log(f"exposome: {len(EXPO)} variables; municipalities with a missing value replaced by the mean: "
    f"{int((wide[EXPO].isna().any(axis=1)).sum())}")


def design(model, idx):
    """Design matrix of a predictor set for rows idx = DataFrame(mun, sex, band)."""
    m = idx["mun"].to_numpy()
    cols = [pd.Series(1.0, index=idx.index, name="const")]
    if model in ("state", "exposome_state"):
        cols.append(UF.iloc[:, 1:].loc[m].set_index(idx.index))
    if model.startswith("exposome"):
        e = X.loc[m].set_index(idx.index)
        cols.append(e)
        if model == "exposome_interactions":
            w = (idx["sex"] == 2).astype(float)
            o = idx["band"].astype(float)
            cols += [w.rename("woman"), o.rename("age_80"), e.mul(w, axis=0).add_suffix(":woman"),
                     e.mul(o, axis=0).add_suffix(":age_80")]
    return pd.concat(cols, axis=1)


MODELS = ["age_sex", "state", "exposome", "exposome_state", "exposome_interactions"]


def bands(c, s):
    """Cells summed to municipality x sex x age band (0 = < 80, 1 = 80+) for series s."""
    g = c.assign(band=(c["age"] >= LAST).astype(int)).groupby(["mun", "sex", "band"])[[s, "E_" + s]].sum()
    g = g[g["E_" + s] > 0].reset_index().rename(columns={s: "O", "E_" + s: "E"})
    return g


def fit(model, g, D=None):
    """Poisson fit of a predictor set on the band rows g (D: their design matrix, built once per model)."""
    if model == "age_sex":
        return None
    D = design(model, g) if D is None else D
    D = D.loc[:, (D.to_numpy() != 0).any(axis=0)]          # e.g. a state absent from the training municipalities
    r = sm_api.GLM(g["O"], D, family=sm_api.families.Poisson(), offset=np.log(g["E"])).fit(maxiter=200)
    return r.params


def predict(model, params, idx, D=None):
    """log RR for rows idx (mun, sex, band); D: their design matrix."""
    if params is None:
        return np.zeros(len(idx))
    D = (design(model, idx) if D is None else D).reindex(columns=params.index, fill_value=0.0)
    return D.to_numpy() @ params.to_numpy()


def grouped_auc(p, case, non):
    """Mann-Whitney AUC from groups with risk p, `case` cases and `non` non-cases (ties count one half)."""
    C, N = case.sum(), non.sum()
    if C <= 0 or N <= 0:
        return np.nan
    t = pd.DataFrame({"p": np.round(p, 14), "c": case, "n": non}).groupby("p").sum().sort_index()
    below = t["n"].cumsum() - t["n"]
    return float((t["c"] * (below + 0.5 * t["n"])).sum() / (C * N))


def deviance(o, mu):
    o, mu = np.asarray(o, float), np.maximum(np.asarray(mu, float), 1e-12)
    with np.errstate(divide="ignore", invalid="ignore"):
        term = np.where(o > 0, o * np.log(o / mu), 0.0)
    return 2 * float(np.sum(term - (o - mu)))


def measures(c, s, lrr):
    """c: cells with the predicted log RR of their municipality x sex x band."""
    mu = c["E_" + s].to_numpy() * np.exp(lrr)
    o = c[s].to_numpy()
    n = c["population"].to_numpy()
    p = mu / n
    non = np.maximum(n - o, 0)
    num = den = 0.0
    strata = c["sex"].to_numpy() * 1000 + c["age"].to_numpy()
    for k in np.unique(strata):
        m = strata == k
        a = grouped_auc(p[m], o[m], non[m])
        w = o[m].sum() * non[m].sum()
        if np.isfinite(a) and w > 0:
            num, den = num + a * w, den + w
    tot = pd.DataFrame({"mun": c["mun"].to_numpy(), "o": o, "mu": mu, "e": c["E_" + s].to_numpy()}).groupby("mun").sum()
    tot = tot[tot["e"] > 0]
    d0, d1 = deviance(tot["o"], tot["e"] * tot["o"].sum() / tot["e"].sum()), deviance(tot["o"], tot["mu"])
    x = np.log(tot["mu"] / tot["e"])
    slope = np.nan
    if x.std() > 1e-9:
        r = sm_api.GLM(tot["o"], sm_api.add_constant(x.rename("x")), family=sm_api.families.Poisson(),
                       offset=np.log(tot["e"])).fit()
        slope = float(r.params["x"])
    return dict(deaths=int(o.sum()), auc=grouped_auc(p, o, non), auc_within=num / den if den else np.nan,
                deviance_explained=1 - d1 / d0, oe=float(o.sum() / mu.sum()), calibration_slope=slope), tot


def attach(c, g, lrr):
    """log RR of the band rows g onto the cells c."""
    k = pd.Series(lrr, index=pd.MultiIndex.from_frame(g[["mun", "sex", "band"]]))
    idx = pd.MultiIndex.from_arrays([c["mun"], c["sex"], (c["age"] >= LAST).astype(int)])
    return k.reindex(idx).fillna(0.0).to_numpy()


def all_rows(c):
    """Every municipality x sex x band of the cells (prediction rows, also where E = 0 in training)."""
    return c.assign(band=(c["age"] >= LAST).astype(int))[["mun", "sex", "band"]].drop_duplicates().reset_index(drop=True)


fold = pd.Series(rng.integers(0, int(pcfg["folds"]), len(muns)), index=muns)
perf, calib, coefs, final = [], [], [], {}
cf = cells["fit"]
rows_fit = all_rows(cf)
for s in SERIES:
    g = bands(cf, s)
    gt = bands(cells["train"], s)
    for model in MODELS:
        # in sample
        Dg = None if model == "age_sex" else design(model, g)            # designs built once per model
        Dr = None if model == "age_sex" else design(model, rows_fit)
        par = fit(model, g, Dg)
        lr = predict(model, par, rows_fit, Dr)
        m_, _ = measures(cf, s, attach(cf, rows_fit, lr))
        perf.append(dict(outcome=s, model=model, scheme="in_sample", **m_))
        if model == pcfg["risk_model"]:
            final[s] = (par, lr)
            r = sm_api.GLM(g["O"], Dg, family=sm_api.families.Poisson(), offset=np.log(g["E"])).fit(
                cov_type="cluster", cov_kwds={"groups": g["mun"].str[:2].astype(int).to_numpy()})
            for v in EXPO:
                coefs.append(dict(outcome=s, variable=v, label=short.get(v, v), group=group_of.get(v, ""),
                                  transform=transform[v], rr=np.exp(r.params[v]),
                                  rr_lo=np.exp(r.params[v] - 1.96 * r.bse[v]),
                                  rr_hi=np.exp(r.params[v] + 1.96 * r.bse[v]), p=r.pvalues[v]))
        if model == "age_sex":
            for sch in ("cv", "leave_one_state_out", "temporal"):
                perf.append(dict(outcome=s, model=model, scheme=sch, **m_))
            continue
        # cross-validation by municipality
        lr_cv = np.zeros(len(rows_fit))
        fr = rows_fit["mun"].map(fold).to_numpy()
        fg = g["mun"].map(fold).to_numpy()
        for k in range(int(pcfg["folds"])):
            pk = fit(model, g[fg != k], Dg[fg != k])
            lr_cv[fr == k] = predict(model, pk, rows_fit[fr == k], Dr[fr == k])
        m_, tot = measures(cf, s, attach(cf, rows_fit, lr_cv))
        perf.append(dict(outcome=s, model=model, scheme="cv", **m_))
        if model == pcfg["risk_model"]:      # calibration by tenths of the predicted RR (equal expected deaths)
            tot = tot.assign(rr=tot["mu"] / tot["e"]).sort_values("rr")
            tot["tenth"] = np.minimum((tot["e"].cumsum() / tot["e"].sum() * 10).apply(np.ceil), 10).astype(int)
            t = tot.groupby("tenth").agg(municipalities=("o", "size"), observed=("o", "sum"), expected=("e", "sum"),
                                         predicted=("mu", "sum"))
            t["predicted_rr"], t["observed_rr"] = t["predicted"] / t["expected"], t["observed"] / t["expected"]
            calib.append(t.reset_index().assign(outcome=s, model=model))
        # leave one state out (state effects cannot be predicted for an unseen state)
        if "state" not in model:
            lr_s = np.zeros(len(rows_fit))
            sr, sg = rows_fit["mun"].str[:2].to_numpy(), g["mun"].str[:2].to_numpy()
            for st in np.unique(sr):
                pk = fit(model, g[sg != st], Dg[sg != st])
                lr_s[sr == st] = predict(model, pk, rows_fit[sr == st], Dr[sr == st])
            m_, _ = measures(cf, s, attach(cf, rows_fit, lr_s))
            perf.append(dict(outcome=s, model=model, scheme="leave_one_state_out", **m_))
        # temporal: RR estimated on the training period, national rates of the fit period
        pt = fit(model, gt)
        m_, _ = measures(cf, s, attach(cf, rows_fit, predict(model, pt, rows_fit, Dr)))
        perf.append(dict(outcome=s, model=model, scheme="temporal", **m_))
    log(f"{s}: models fitted")

perf = pd.DataFrame(perf)
perf.insert(1, "label", perf["outcome"].map(lambda o: defs[o]["label"] if o in defs else "All causes"))
perf.to_csv(sm.output.performance, sep="\t", index=False, float_format="%.5g")
pd.concat(calib)[["outcome", "model", "tenth", "municipalities", "observed", "expected", "predicted", "observed_rr",
                  "predicted_rr"]].to_csv(sm.output.calibration, sep="\t", index=False, float_format="%.5g")
pd.DataFrame(coefs).to_csv(sm.output.coefficients, sep="\t", index=False, float_format="%.5g")
log(perf[perf["scheme"].isin(["cv", "leave_one_state_out"])].to_string())

# ---- risks: period life table with competing risks -----------------------------------------------------------------
rate = {s: (nat_fit[s] / nat_fit["population"]) for s in SERIES}          # index (sex, age)
grid = pd.MultiIndex.from_product([muns, [1, 2], [0, 1]], names=["mun", "sex", "band"]).to_frame(index=False)


def rr_table(s):
    par = final[s][0]
    lr = predict(pcfg["risk_model"], par, grid)
    return pd.Series(np.exp(lr), index=pd.MultiIndex.from_frame(grid)).unstack("band")   # columns 0, 1


def risks(m_d, m_all):
    """m_d, m_all: arrays (n, ages) of yearly rates. Returns lifetime and horizon risks (n, start ages)."""
    m_d = np.minimum(m_d, m_all)
    share = np.divide(m_d, m_all, out=np.zeros_like(m_d), where=m_all > 0)
    life, hor = [], []
    for a0 in START:
        i0 = AGES.index(a0)
        S = np.ones(len(m_d))
        tot = np.zeros(len(m_d))
        h = np.zeros(len(m_d))
        left = float(HORIZON)
        for i in range(i0, len(AGES)):
            last = i == len(AGES) - 1
            width = np.inf if last else 5.0
            die = S * (1.0 if last else 1 - np.exp(-5 * m_all[:, i]))
            tot += share[:, i] * die
            if left > 0:        # years of the horizon spent in this age group
                w = left if last else min(left, 5.0)
                h += share[:, i] * S * (1 - np.exp(-w * m_all[:, i]))
                left -= w if not last else left
            if not last:
                S = S * np.exp(-width * m_all[:, i])
        life.append(tot)
        hor.append(h)
    return np.array(life).T, np.array(hor).T


RRall = rr_table(ALL)
out = []
nat_rows = []
for s in OUTCOMES:
    RRd = rr_table(s)
    for sex in (1, 2):
        base_d = np.array([rate[s].get((sex, a), 0.0) for a in AGES])
        base_a = np.array([rate[ALL].get((sex, a), 0.0) for a in AGES])
        band = np.array([int(a >= LAST) for a in AGES])
        rd = RRd.xs(sex, level="sex").reindex(muns)
        ra = RRall.xs(sex, level="sex").reindex(muns)
        m_d = base_d[None, :] * rd.to_numpy()[:, band]
        m_a = base_a[None, :] * ra.to_numpy()[:, band]
        life, hor = risks(m_d, m_a)
        nl, nh = risks(base_d[None, :], base_a[None, :])
        # one RR per municipality x sex for the tables: the deaths-weighted mean over the two age bands
        wd = np.array([nat_fit.loc[(sex, a), s] for a in AGES])
        w = np.array([wd[band == 0].sum(), wd[band == 1].sum()]) / wd.sum()
        rr_one = rd.to_numpy() @ w
        for j, a0 in enumerate(START):
            out.append(pd.DataFrame({"outcome": s, "mun": muns, "sex": sex, "start_age": a0, "rr": rr_one,
                                     "rr_all_causes": ra.to_numpy() @ w,
                                     "lifetime_risk_pct": 100 * life[:, j], "horizon_risk_pct": 100 * hor[:, j]}))
            nat_rows.append(dict(outcome=s, sex=sex, start_age=a0, percentile="national rates",
                                 rr=1.0, lifetime_risk_pct=100 * nl[0, j], horizon_risk_pct=100 * nh[0, j]))
out = pd.concat(out)
out.to_csv(sm.output.risks, sep="\t", index=False, float_format="%.5g", compression="gzip")
out[out["start_age"] == int(pcfg["map_age"])].to_csv(sm.output.municipality, sep="\t", index=False, float_format="%.5g")
PCT = [5, 25, 50, 75, 95]
q = (out.groupby(["outcome", "sex", "start_age"])[["rr", "lifetime_risk_pct", "horizon_risk_pct"]]
     .quantile([p / 100 for p in PCT]).reset_index().rename(columns={"level_3": "percentile"}))
q["percentile"] = "P" + (q["percentile"] * 100).round().astype(int).astype(str)
pct = pd.concat([pd.DataFrame(nat_rows), q]).sort_values(["outcome", "sex", "start_age"], kind="stable")
pct.insert(1, "label", pct["outcome"].map(lambda o: defs[o]["label"]))
pct["horizon_years"] = HORIZON
pct.to_csv(sm.output.percentiles, sep="\t", index=False, float_format="%.4g")
log(pct[pct["start_age"] == int(pcfg["map_age"])].to_string())
