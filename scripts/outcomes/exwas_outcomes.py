"""Exposome-wide association study of the outcomes of config `outcomes.definitions` with the exposome of earlier
census years (Snakemake script).

Outcome: observed deaths per municipality in the period `outcomes.period`, offset log(expected deaths) from national
sex x age rates (scripts/outcomes/observed_expected.py), so exp(beta) is a ratio of SMRs: mortality above or below the
level expected for the municipality's age and sex structure. Exposures: the variables of results/exposome_long.tsv with values for at
least `outcomes.exwas.min_coverage` of the municipalities in each census year of `outcomes.exwas.exposome_years` (years
before the outcome period: lagged exposome); only the variables drawn on the municipal maps
(scripts/exposome/map_variables.py; user decision 2026-12-05), labelled and grouped as in the map figures; log1p when |skewness| > `skew_log` and all values >= 0; z-score, so RR is
per 1 SD of that year's municipal distribution.

Model: negative binomial NB2 (statsmodels), one exposure at a time, adjusted for the outcome's `adjust` columns of
data/outcome_adjusters.tsv (z-scores: % ill-defined causes = registration quality) and state fixed effects; cluster-robust SE by state. Municipalities with
expected > 0, the outcome, the adjusters and the exposure observed. Benjamini-Hochberg within outcome x exposome year; marked = q < alpha and RR
beyond `mark_min_rr` (either direction). Moran's I of the Pearson residuals of the null model (adjusters only), k
nearest centroids, permutation p value: residual spatial structure means the CIs are too narrow.

Outputs: results/exwas_outcomes.tsv (outcome, exposome_year, exposure, label, group (map set), transform, n, cases (deaths), rr, rr_lo,
rr_hi, p, q_bh, marked, alpha, converged) and results/exwas_outcomes_moran.tsv.
"""
import os
import sys
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as smapi
from scipy.sparse import csr_matrix
from scipy.spatial import cKDTree
from scipy.stats import skew
from statsmodels.stats.multitest import multipletests

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "exposome"))
from map_variables import map_variables  # noqa: E402

warnings.simplefilter("ignore")
cfg = sm.config["outcomes"]["exwas"]
rng = np.random.default_rng(int(cfg["seed"]))

oe = pd.read_csv(sm.input.observed_expected, sep="\t", dtype={"mun": str})
oe = oe[oe["period"] == "-".join(str(y) for y in sm.config["outcomes"]["period"])].drop(columns="period")
adjusters = pd.read_csv(sm.input.adjusters, sep="\t", dtype={"mun": str}).set_index("mun")
long = pd.read_csv(sm.input.exposome, sep="\t", dtype={"mun": str})
mapped, group_of, short = map_variables(sm.config)
coords = pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str}).set_index("mun")
muns = coords.index
uf = pd.Series(muns.str[:2], index=muns)

lat, lon = np.radians(coords["lat"]), np.radians(coords["lon"])
xyz = np.column_stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])
k = int(cfg["moran_k"])
_, nb = cKDTree(xyz).query(xyz, k + 1)
pos = {m: i for i, m in enumerate(muns)}


def moran(resid):
    idx = np.array([pos[m] for m in resid.index])
    keep = np.zeros(len(muns), bool)
    keep[idx] = True
    z = np.zeros(len(muns))
    z[idx] = resid.values - resid.values.mean()
    rows = np.repeat(np.arange(len(muns)), k)
    cols = nb[:, 1:].ravel()
    ok = keep[rows] & keep[cols]
    W = csr_matrix((np.ones(ok.sum()), (rows[ok], cols[ok])), shape=(len(muns), len(muns)))
    rs = np.asarray(W.sum(axis=1)).ravel()
    W = csr_matrix(W.multiply(1 / np.where(rs > 0, rs, 1)[:, None]))
    zz = z[idx]

    def stat(v):
        full = np.zeros(len(muns))
        full[idx] = v
        return (v @ (W @ full)[idx]) / (v @ v)
    i_obs = stat(zz)
    perm = np.array([stat(rng.permutation(zz)) for _ in range(int(cfg["moran_permutations"]))])
    return i_obs, (1 + np.sum(perm >= i_obs)) / (1 + len(perm))


def ok_fit(r):
    """Converged, finite estimates and SEs, and overdispersion not collapsed to 0 (a degenerate optimum seen with
    BFGS from the default start: alpha 0, log-likelihood far below the null model's)."""
    return (bool(r.mle_retvals.get("converged", True)) and np.isfinite(r.params).all() and np.isfinite(r.bse).all()
            and r.params["alpha"] > 1e-6)


def fit(y, offset, design, groups, start=None):
    """NB2 fit by BFGS (from `start` = the null model's estimates with the exposure at 0, when given); Newton (from
    the BFGS estimates when usable) when BFGS fails, does not converge or gives non-finite or degenerate estimates."""
    model = smapi.NegativeBinomial(y, smapi.add_constant(design, has_constant="add"), offset=offset)
    kw = dict(disp=0, cov_type="cluster", cov_kwds={"groups": groups})
    try:
        r = model.fit(start_params=start, maxiter=500, method="bfgs", **kw)
        if ok_fit(r):
            return r
        start = r.params if np.isfinite(r.params).all() else None
    except np.linalg.LinAlgError:
        start = None
    try:
        return model.fit(start_params=start, maxiter=200, method="newton", **kw)
    except np.linalg.LinAlgError:
        return model.fit(maxiter=200, method="newton", **kw)


rows, morans = [], []
for year in [int(y) for y in cfg["exposome_years"]]:
    wide = long[long["year"] == year].pivot(index="mun", columns="variable", values="value").reindex(muns)
    cover = wide.notna().mean()
    exposures = [v for v in mapped if v in wide.columns and cover[v] >= float(cfg["min_coverage"])]
    dropped = [v for v in mapped if v not in exposures]
    print(f"exposome {year}: {len(exposures)} exposures (coverage < {cfg['min_coverage']}: {', '.join(dropped)})",
          file=sys.stderr)
    for name, g in oe.groupby("outcome", sort=False):
        g = g.set_index("mun").reindex(muns)
        adj_cols = list(sm.config["outcomes"]["definitions"][name].get("adjust", []))
        A = adjusters.reindex(muns)[adj_cols]
        base_ok = (g["expected"] > 0) & g["observed"].notna() & A.notna().all(axis=1)
        for e in [None] + exposures:
            ok = base_ok & (wide[e].notna() if e else True)
            idx = muns[ok]
            a = A.loc[idx]
            B = (a - a.mean()) / a.std()
            B = pd.concat([B, pd.get_dummies(uf[idx], prefix="uf", drop_first=True, dtype=float)], axis=1)
            B = B.loc[:, B.std() > 0]          # a state with no municipality left leaves an all-zero dummy
            y, off = g.loc[idx, "observed"].to_numpy().astype(float), np.log(g.loc[idx, "expected"].to_numpy())
            groups = pd.factorize(uf[idx])[0]
            if e is None:
                r = fit(y, off, B, groups)
                null_params = r.params
                mu = np.exp(off + smapi.add_constant(B, has_constant="add").to_numpy() @ r.params[:-1].to_numpy())
                al = r.params["alpha"]
                resid = pd.Series((y - mu) / np.sqrt(mu + al * mu ** 2), index=idx)
                i_obs, p_perm = moran(resid)
                morans.append(dict(outcome=name, exposome_year=year, n=len(idx), cases=int(y.sum()),
                                   alpha=al, adjusters="; ".join(f"{c} RR {np.exp(r.params[c]):.3f}"
                                                                 for c in adj_cols), moran_i=i_obs,
                                   p_perm=p_perm))
                continue
            x = wide.loc[idx, e].astype(float)
            transform = "z"
            if abs(skew(x)) > float(cfg["skew_log"]) and x.min() >= 0:
                x, transform = np.log1p(x), "log1p, z"
            if x.std() == 0:
                continue
            X = pd.concat([((x - x.mean()) / x.std()).rename("exposure"), B], axis=1)
            try:
                start = None
                if list(null_params.index) == ["const"] + list(B.columns) + ["alpha"]:
                    start = np.r_[null_params.iloc[0], 0.0, null_params.iloc[1:].to_numpy()]
                r = fit(y, off, X, groups, start)
            except np.linalg.LinAlgError:
                print(f"  {name} x {year} x {e}: singular (not estimable)", file=sys.stderr)
                continue
            b, se = r.params["exposure"], r.bse["exposure"]
            rows.append(dict(outcome=name, exposome_year=year, exposure=e, label=short[e],
                             group=group_of[e], transform=transform, n=len(idx), cases=int(y.sum()),
                             rr=np.exp(b), rr_lo=np.exp(b - 1.96 * se), rr_hi=np.exp(b + 1.96 * se),
                             p=r.pvalues["exposure"], alpha=r.params["alpha"],
                             converged=ok_fit(r)))
        m = morans[-1]
        print(f"  {name} x {year}: {m['cases']:,} cases, {m['n']} municipalities; alpha {m['alpha']:.3f}; "
              f"adjusters per SD: {m['adjusters']}; Moran I {m['moran_i']:.3f} (p {m['p_perm']:.3f})",
              file=sys.stderr)

res = pd.DataFrame(rows)
res["q_bh"] = np.nan
for _, g in res.groupby(["outcome", "exposome_year"]):
    g = g[g["converged"] & g["p"].notna()]   # a NaN p would turn every q of the family into NaN
    res.loc[g.index, "q_bh"] = multipletests(g["p"], method="fdr_bh")[1]
thr = float(cfg["mark_min_rr"])
res["marked"] = (res["q_bh"] < float(cfg["alpha"])) & ((res["rr"] >= thr) | (res["rr"] <= 1 / thr))
if not res["converged"].all():
    print("NOT CONVERGED:\n" + res.loc[~res["converged"], ["outcome", "exposome_year", "exposure"]].to_string(),
          file=sys.stderr)
cols = ["outcome", "exposome_year", "exposure", "label", "group", "transform", "n", "cases", "rr", "rr_lo", "rr_hi",
        "p", "q_bh", "marked", "alpha", "converged"]
res[cols].to_csv(sm.output.table, sep="\t", index=False, float_format="%.5g")
pd.DataFrame(morans).to_csv(sm.output.moran, sep="\t", index=False, float_format="%.4g")
for (o, yr), g in res.groupby(["outcome", "exposome_year"], sort=False):
    top = g[g["marked"]].sort_values("rr")
    print(f"{o} x {yr}: q < {cfg['alpha']} in {int((g['q_bh'] < cfg['alpha']).sum())} of {len(g)}; marked "
          f"{len(top)}: " + "; ".join(f"{r.exposure} {r.rr:.2f}" for r in top.itertuples()), file=sys.stderr)
