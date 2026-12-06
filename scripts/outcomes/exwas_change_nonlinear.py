"""Non-linear exposure-response of the change ExWAS (Snakemake script).

User request 2026-12-06 ("não linearidade"), adapted from the cancer project (scripts/exposome/exwas_nonlinear.py,
git 5b7073a; after Legaz, Moguilner et al., Nat Med 2026). Same design as the change ExWAS
(scripts/outcomes/change_design.py: binomial model of O2 / (O1 + O2), offset log(E2 / E1), adjuster change and state
fixed effects); each exposure enters
- linearly (one coefficient, as the ExWAS), or
- as a natural cubic regression spline (patsy `cr`, `outcomes.nonlinear.df` df, knots at quantiles, centred), i.e.
  df - 1 extra parameters.
The binomial counts are over-dispersed, so the comparison is quasi-likelihood: dispersion phi = Pearson chi2 / residual
df of the spline model, F = (deviance linear - deviance spline) / extra df / phi, and delta QAIC = (deviance
difference) / phi - 2 x extra df. Non-linear = BH q (within outcome) < `outcomes.exwas.alpha` and delta QAIC >
`outcomes.nonlinear.delta_qaic` (10, as the cancer project's delta AIC).
Curves: RR of the change relative to the municipality at the exposure median, on the percentiles
`outcomes.nonlinear.percentiles` of the exposure, spline and linear, 95% CI by the delta method with state-clustered
covariance.

Outputs: <nonlinear>.tsv (outcome, exposure, label, group, transform, n, rr_linear, dispersion, deviance_diff,
df_extra, F, p_nonlinear, q_bh, delta_qaic, nonlinear) and <curves>.tsv (outcome, exposure, model, percentile,
value (raw scale), rr, rr_lo, rr_hi).
"""
import sys
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as smapi
from patsy import build_design_matrices, dmatrix
from scipy.stats import f as fdist
from statsmodels.stats.multitest import multipletests

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.scriptdir)
import change_design as cd  # noqa: E402

warnings.simplefilter("ignore")
cfg, outcomes, exposures, (short, group_of) = cd.load(sm)
ncfg = cfg["nonlinear"]
DF = int(ncfg["df"])
PCTS = np.array(ncfg["percentiles"], dtype=float)


def glm(d, X, cluster=False):
    m = smapi.GLM(np.column_stack([d["y2"], d["n"] - d["y2"]]), X, family=smapi.families.Binomial(),
                  offset=d["off"].to_numpy())
    if cluster:
        return m.fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(d["uf"])[0]}, maxiter=200)
    return m.fit(maxiter=200)


rows, curves = [], []
for name, d0 in outcomes.items():
    for e, (x, raw, tr) in exposures.items():
        d = d0[x.reindex(d0.index).notna()].copy()
        d["x"] = x[d.index]
        base = pd.concat([pd.Series(1.0, index=d.index, name="const"), cd.z(d["adj"]).rename("adj"),
                          pd.get_dummies(d["uf"], prefix="uf", drop_first=True, dtype=float)], axis=1)
        base = base.loc[:, (base.std() > 0) | (base.columns == "const")]
        try:
            lin = glm(d, pd.concat([base, d["x"]], axis=1), cluster=True)
            S = dmatrix(f"cr(x, df={DF}, constraints='center') - 1", d, return_type="dataframe")
            S.columns = [f"s{i}" for i in range(S.shape[1])]
            Xs = pd.concat([base, S], axis=1)
            spl0 = glm(d, Xs)
            lin0 = glm(d, pd.concat([base, d["x"]], axis=1))
        except (np.linalg.LinAlgError, ValueError) as err:
            print(f"{name} {e}: {err}", file=sys.stderr)
            continue
        phi = spl0.pearson_chi2 / spl0.df_resid
        dd = max(lin0.deviance - spl0.deviance, 0.0)
        k = S.shape[1] - 1
        F = dd / k / phi
        rows.append(dict(outcome=name, exposure=e, transform=tr, n=len(d), rr_linear=np.exp(lin.params["x"]),
                         dispersion=phi, deviance_diff=dd, df_extra=k, F=F,
                         p_nonlinear=fdist.sf(F, k, spl0.df_resid), delta_qaic=dd / phi - 2 * k))
        # curves relative to the median, on percentiles of the exposure among the fitted municipalities
        spl = glm(d, Xs, cluster=True)
        grid = np.percentile(d["x"], PCTS)
        med = np.median(d["x"])
        B = build_design_matrices([S.design_info], {"x": np.append(grid, med)})[0]
        B = np.asarray(B)
        D = B[:-1] - B[-1]
        cols = list(S.columns)
        bvec, V = spl.params[cols].to_numpy(), spl.cov_params().loc[cols, cols].to_numpy()
        eta, se = D @ bvec, np.sqrt(np.einsum("ij,jk,ik->i", D, V, D))
        rawv = np.percentile(raw[d.index].dropna(), PCTS)
        bl, sl = lin.params["x"], lin.bse["x"]
        for p, g, r, et, s in zip(PCTS, grid, rawv, eta, se):
            curves.append(dict(outcome=name, exposure=e, model="spline", percentile=p, value=r, rr=np.exp(et),
                               rr_lo=np.exp(et - 1.96 * s), rr_hi=np.exp(et + 1.96 * s)))
            el, sel = bl * (g - med), abs(g - med) * sl
            curves.append(dict(outcome=name, exposure=e, model="linear", percentile=p, value=r, rr=np.exp(el),
                               rr_lo=np.exp(el - 1.96 * sel), rr_hi=np.exp(el + 1.96 * sel)))
res = pd.DataFrame(rows)
res["label"] = res["exposure"].map(short)
res["group"] = res["exposure"].map(group_of)
res["q_bh"] = np.nan
for _, g in res.groupby("outcome"):
    res.loc[g.index, "q_bh"] = multipletests(g["p_nonlinear"], method="fdr_bh")[1]
res["nonlinear"] = (res["q_bh"] < float(cfg["exwas"]["alpha"])) & (res["delta_qaic"] > float(ncfg["delta_qaic"]))
for o, g in res.groupby("outcome", sort=False):
    nl = g[g["nonlinear"]].sort_values("delta_qaic", ascending=False)
    print(f"{o}: dispersion {g['dispersion'].median():.2f}; non-linear {len(nl)} of {len(g)}: "
          + "; ".join(f"{r.exposure} (dQAIC {r.delta_qaic:.0f})" for r in nl.itertuples()), file=sys.stderr)
res[["outcome", "exposure", "label", "group", "transform", "n", "rr_linear", "dispersion", "deviance_diff",
     "df_extra", "F", "p_nonlinear", "q_bh", "delta_qaic", "nonlinear"]].to_csv(
    sm.output.table, sep="\t", index=False, float_format="%.5g")
pd.DataFrame(curves).to_csv(sm.output.curves, sep="\t", index=False, float_format="%.5g")
