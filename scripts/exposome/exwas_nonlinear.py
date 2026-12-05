"""Non-linear exposure-response curves of the ExWAS (Snakemake script).

Adapted from Legaz, Moguilner et al. (Nat Med 2026), who fitted one GAM per exposure and compared it with the
null by AIC. Here each exposure of the adjusted negative binomial ExWAS (exwas.py: offset log(expected deaths),
death-certificate indicators `exwas.adjust` + state fixed effects, same exposure coding: log(1 + x) for
`exwas.log_variables`, z-score) enters twice, per site:

- linear: one coefficient (as the ExWAS);
- spline: natural cubic regression spline (patsy `cr`, config `nonlinear.df` degrees of freedom, knots at
  quantiles, sum-to-zero constraint), i.e. df - 1 extra parameters over the linear model.

Delta AIC = AIC(linear) - AIC(spline): > `nonlinear.delta_aic` (10, as the paper) = strong evidence of a
non-linear shape. Likelihood-ratio test of the extra df as well (BH over all tests). Curves: rate ratio relative
to the municipality at the exposure median, on the percentiles `nonlinear.percentiles` of the exposure
distribution, 95% CI by the delta method with state-clustered covariance. Linear curves are given on the same grid.

Outputs: results/exwas_nonlinear.tsv (site, exposure, aic_linear, aic_spline, delta_aic, lr, df_extra, p_lr, q_bh,
nonlinear), results/exwas_nonlinear_curves.tsv (site, exposure, model, percentile, value, rr, rr_lo, rr_hi).
"""
import os
import sys
import warnings

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
from multiprocessing import Pool  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import statsmodels.api as smapi  # noqa: E402
from patsy import build_design_matrices, dmatrix  # noqa: E402
from scipy.stats import chi2  # noqa: E402
from statsmodels.stats.multitest import multipletests  # noqa: E402

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
warnings.simplefilter("ignore")
cfg = sm.config["nonlinear"]
ecfg = sm.config["exwas"]

oe = pd.read_csv(sm.input.observed, sep="\t", dtype={"mun": str})
X = pd.read_csv(sm.input.matrix, sep="\t", dtype={"mun": str, "uf": str}).set_index("mun")
var = pd.read_csv(sm.input.variables, sep="\t")
adjust = list(ecfg["adjust"])
exposures = [v for v in var["variable"] if v not in adjust]
X = X.dropna(subset=exposures + adjust)
Z = X[exposures + adjust].copy()
for v in ecfg["log_variables"]:
    Z[v] = np.log1p(Z[v])
Z = (Z - Z.mean()) / Z.std()
UF = pd.get_dummies(X["uf"], prefix="uf", drop_first=True, dtype=float)
base = pd.concat([Z[adjust], UF], axis=1).to_numpy()
groups = pd.factorize(X["uf"])[0]
n = len(X)
pcts = np.array(cfg["percentiles"], dtype=float)
df = int(cfg["df"])


def fit(y, offset, design):
    A = np.column_stack([np.ones(n), design, base])
    return smapi.NegativeBinomial(y, A, offset=offset).fit(disp=0, method="bfgs", maxiter=1000, cov_type="cluster",
                                                            cov_kwds={"groups": groups})


def curve(res, Bgrid, Bref, k):
    """log RR of the grid vs the reference row for the first k exposure coefficients (after the intercept)."""
    D = Bgrid - Bref
    b = res.params[1:1 + k]
    V = res.cov_params()[1:1 + k, 1:1 + k]
    est = D @ b
    se = np.sqrt(np.einsum("ij,jk,ik->i", D, V, D))
    return est, se


def task(args):
    site, e = args
    s = oe[oe["site"] == site].set_index("mun").reindex(X.index)
    y, offset = s["observed"].to_numpy(), np.log(s["expected"].to_numpy())
    x = Z[e].to_numpy()
    # natural cubic regression spline, sum-to-zero constraint: identifiable together with the model's constant
    S = dmatrix(f"cr(x, df={df}, constraints='center') - 1", {"x": x}, return_type="dataframe")
    info = S.design_info
    lin = fit(y, offset, x[:, None])
    spl = fit(y, offset, S.to_numpy())
    grid = np.quantile(x, pcts / 100)
    ref = np.median(x)
    Bg = np.asarray(build_design_matrices([info], {"x": grid})[0])
    Br = np.asarray(build_design_matrices([info], {"x": np.array([ref])})[0])
    es, ss = curve(spl, Bg, Br, S.shape[1])
    el, sl = curve(lin, grid[:, None], np.array([[ref]]), 1)
    raw = X[e].to_numpy()
    value = np.quantile(raw, pcts / 100)
    rows = []
    for model, est, se in [("spline", es, ss), ("linear", el, sl)]:
        for p, v, b, s_ in zip(pcts, value, est, se):
            rows.append(dict(site=site, exposure=e, model=model, percentile=p, value=v, rr=np.exp(b),
                             rr_lo=np.exp(b - 1.96 * s_), rr_hi=np.exp(b + 1.96 * s_)))
    lr = 2 * (spl.llf - lin.llf)
    k_extra = S.shape[1] - 1
    ok = bool(lin.mle_retvals.get("converged", True)) and bool(spl.mle_retvals.get("converged", True))
    summary = dict(site=site, exposure=e, aic_linear=lin.aic, aic_spline=spl.aic, delta_aic=lin.aic - spl.aic,
                   lr=lr, df_extra=k_extra, p_lr=chi2.sf(max(lr, 0), k_extra), converged=ok)
    return summary, rows


jobs = [(site, e) for site in sm.config["asr"]["sites"] for e in exposures]
with Pool(sm.threads) as pool:
    out = pool.map(task, jobs, chunksize=2)
res = pd.DataFrame([o[0] for o in out])
res["q_bh"] = multipletests(res["p_lr"], method="fdr_bh")[1]
res["nonlinear"] = res["delta_aic"] > float(cfg["delta_aic"])
res.to_csv(sm.output.table, sep="\t", index=False, float_format="%.5g")
pd.DataFrame([r for o in out for r in o[1]]).to_csv(sm.output.curves, sep="\t", index=False, float_format="%.5g")
if not res["converged"].all():
    print("NOT CONVERGED:\n" + res.loc[~res["converged"], ["site", "exposure"]].to_string(), file=sys.stderr)
print(f"{len(res)} site x exposure pairs; delta AIC > {cfg['delta_aic']}: {int(res['nonlinear'].sum())}; "
      f"q < 0.05: {int((res['q_bh'] < 0.05).sum())}", file=sys.stderr)
print(res.sort_values("delta_aic", ascending=False).head(25).to_string(), file=sys.stderr)
