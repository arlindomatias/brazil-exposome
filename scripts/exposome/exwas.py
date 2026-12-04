"""Exposome-wide association study (ExWAS) of municipal cancer mortality, one model per site x exposure.

Snakemake script. Outcome: observed deaths per municipality and site, with log(expected deaths) (indirect
age-sex standardisation, data/municipality_site_observed_expected.tsv) as offset, so exp(beta) is a ratio of
standardised mortality ratios (SMR). Exposures: the variables of results/exposome_matrix.tsv except the
adjustment variables (config `exwas.adjust`); those listed in `exwas.log_variables` are log(1 + x)
transformed; every exposure is then standardised (z-score), so the rate ratio (RR) is per 1 SD.

Model: negative binomial (NB2, statsmodels; over-dispersion estimated), one exposure at a time, adjusted for the
adjustment variables (death-certificate indicators of registration and access, z-scores) and state (UF) fixed
effects, which absorb between-state differences (registration, region, climate zone). Only the adjusted model is
fitted (user decision 2026-12-04; a crude model, offset + exposure only, was dropped).
Standard errors are cluster-robust by state (neighbouring municipalities are alike: spatial autocorrelation).
P values corrected with Benjamini-Hochberg over all site x exposure tests.

Spatial diagnostic: Moran's I of the Pearson residuals of the null model (adjustment variables + state, no
exposure), k nearest neighbours (config `exwas.moran_k`) by great-circle distance between
municipality centroids, row-standardised; p value from `exwas.moran_permutations` permutations.

Outputs: results/exwas.tsv (site, exposure, label, domain, model, n, deaths, rr, rr_lo, rr_hi, p, q_bh, alpha)
and results/exwas_moran.tsv (site, model, moran_i, p_perm).
"""
import sys
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as smapi
from scipy.sparse import csr_matrix
from scipy.spatial import cKDTree
from statsmodels.stats.multitest import multipletests

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
warnings.simplefilter("ignore")
cfg = sm.config["exwas"]
rng = np.random.default_rng(int(cfg["seed"]))

oe = pd.read_csv(sm.input.observed, sep="\t", dtype={"mun": str})
X = pd.read_csv(sm.input.matrix, sep="\t", dtype={"mun": str, "uf": str}).set_index("mun")
var = pd.read_csv(sm.input.variables, sep="\t")
coords = pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str}).set_index("mun")

adjust = list(cfg["adjust"])
exposures = [v for v in var["variable"] if v not in adjust]
X = X.dropna(subset=exposures + adjust)
Z = X[exposures + adjust].copy()
for v in cfg["log_variables"]:
    Z[v] = np.log1p(Z[v])
Z = (Z - Z.mean()) / Z.std()
uf = X["uf"]
uf_dummies = pd.get_dummies(uf, prefix="uf", drop_first=True, dtype=float)

# k-nearest-neighbour weights on the unit sphere (chord distance orders like great-circle distance)
lat, lon = np.radians(coords.loc[X.index, "lat"]), np.radians(coords.loc[X.index, "lon"])
xyz = np.column_stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])
k = int(cfg["moran_k"])
_, nb = cKDTree(xyz).query(xyz, k + 1)
n = len(X)
W = csr_matrix((np.full(n * k, 1 / k), (np.repeat(np.arange(n), k), nb[:, 1:].ravel())), shape=(n, n))


def moran(r):
    z = r - r.mean()
    i_obs = (z @ (W @ z)) / (z @ z)          # row-standardised weights: sum of weights = n
    perm = np.array([(zp @ (W @ zp)) / (zp @ zp) for zp in (rng.permutation(z) for _ in range(cfg["moran_permutations"]))])
    return i_obs, (1 + np.sum(perm >= i_obs)) / (1 + len(perm))


def fit(y, offset, design):
    model = smapi.NegativeBinomial(y, smapi.add_constant(design, has_constant="add"), offset=offset)
    return model.fit(disp=0, maxiter=300, method="bfgs", cov_type="cluster",
                     cov_kwds={"groups": pd.factorize(uf)[0]})


def pearson(res, y, offset, design):
    mu = np.exp(offset + smapi.add_constant(design, has_constant="add") @ res.params[:-1].values)
    a = res.params["alpha"]
    return (y - mu) / np.sqrt(mu + a * mu ** 2)


rows, morans = [], []
label = dict(zip(var["variable"], var["label"]))
domain = dict(zip(var["variable"], var["domain"]))
for site in sm.config["asr"]["sites"]:
    s = oe[oe["site"] == site].set_index("mun").reindex(X.index)
    y, offset = s["observed"].to_numpy(), np.log(s["expected"].to_numpy())
    base = {"adjusted": pd.concat([Z[adjust], uf_dummies], axis=1)}
    for model, B in base.items():
        resid = pearson(fit(y, offset, B), y, offset, B)   # null model: no exposure
        i_obs, p_perm = moran(np.asarray(resid))
        morans.append(dict(site=site, model=model, moran_i=i_obs, p_perm=p_perm))
        for e in exposures:
            r = fit(y, offset, pd.concat([Z[[e]], B], axis=1))
            b, se = r.params[e], r.bse[e]
            rows.append(dict(site=site, exposure=e, label=label[e], domain=domain[e], model=model, n=n,
                             deaths=int(y.sum()), rr=np.exp(b), rr_lo=np.exp(b - 1.96 * se),
                             rr_hi=np.exp(b + 1.96 * se), p=r.pvalues[e], alpha=r.params["alpha"],
                             converged=bool(r.mle_retvals.get("converged", True))))
    print(f"{site}: {int(y.sum()):,} deaths; Moran I {morans[-1]['moran_i']:.3f}", file=sys.stderr)

res = pd.DataFrame(rows)
res["q_bh"] = np.nan
for model, g in res.groupby("model"):
    res.loc[g.index, "q_bh"] = multipletests(g["p"], method="fdr_bh")[1]
if not res["converged"].all():
    print("NOT CONVERGED:\n" + res.loc[~res["converged"], ["site", "exposure", "model"]].to_string(), file=sys.stderr)
res.to_csv(sm.output.table, sep="\t", index=False, float_format="%.5g")
pd.DataFrame(morans).to_csv(sm.output.moran, sep="\t", index=False, float_format="%.4g")
for model, g in res.groupby("model"):
    print(f"{model}: {int((g['q_bh'] < 0.05).sum())} of {len(g)} with q < 0.05", file=sys.stderr)
