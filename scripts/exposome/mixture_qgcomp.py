"""Mixture model of the municipal exposome: quantile g-computation per cancer site (Snakemake script).

Quantile g-computation (Keil et al. 2020, Environ Health Perspect 128:047004), non-bootstrap form (as
qgcomp.noboot in the R package qgcomp), which for a model without interactions is exact:
1. each mixture exposure (config `mixture.domains` of results/exposome_variables.tsv) is turned into quantile
   scores 0 .. q-1 (`mixture.quantiles`, national quantiles of the municipalities, ties averaged);
   exposures in `mixture.reverse` are reversed (q-1 - score) so that a higher score always means more
   deprivation (less income, education, formal work, urbanisation, services, manufacturing);
2. one negative binomial model (NB2) per site with all scores together, offset log(expected deaths) (indirect
   age-sex standardisation), the ExWAS adjustment variables (`exwas.adjust`), the covariates `mixture.covariates`
   (z-scores; climate) and state fixed effects; standard errors cluster-robust by state;
3. psi = sum of the mixture coefficients: log rate ratio when every exposure rises by one quantile together;
   Var(psi) = 1' V 1 from the cluster-robust covariance. RR per quantile = exp(psi); RR from the lowest to the
   highest quantile of every exposure = exp((q - 1) psi).
4. weights: positive coefficients divided by their sum (positive weights, summing to 1) and negative ones by
   theirs (negative weights); psi_pos and psi_neg are those two sums. Weights describe the fitted model, they
   are unstable for strongly correlated exposures and have no confidence interval.

Outputs: results/mixture_qgcomp.tsv (site, n, deaths, quantiles, psi, se, rr_quantile (+ CI), rr_full (+ CI), p,
q_bh, psi_pos, psi_neg) and results/mixture_weights.tsv (site, exposure, label, domain, reversed, beta, direction,
weight).
"""
import sys
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as smapi
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
warnings.simplefilter("ignore")
mcfg, ecfg = sm.config["mixture"], sm.config["exwas"]
q = int(mcfg["quantiles"])

oe = pd.read_csv(sm.input.observed, sep="\t", dtype={"mun": str})
X = pd.read_csv(sm.input.matrix, sep="\t", dtype={"mun": str, "uf": str}).set_index("mun")
var = pd.read_csv(sm.input.variables, sep="\t")
mix = var.loc[var["domain"].isin(mcfg["domains"]), "variable"].tolist()
reverse = set(mcfg["reverse"])
if not reverse <= set(mix):
    raise ValueError(f"mixture.reverse not in the mixture: {reverse - set(mix)}")
covs = list(ecfg["adjust"]) + list(mcfg["covariates"])
X = X.dropna(subset=mix + covs)
n = len(X)

S = pd.DataFrame(index=X.index)
for v in mix:
    s = np.minimum(np.floor(X[v].rank(pct=True, method="average") * q), q - 1)
    S[v] = (q - 1 - s) if v in reverse else s
Z = X[covs].copy()
for v in set(ecfg["log_variables"]) & set(covs):
    Z[v] = np.log1p(Z[v])
Z = (Z - Z.mean()) / Z.std()
uf = X["uf"]
design = smapi.add_constant(pd.concat([S, Z, pd.get_dummies(uf, prefix="uf", drop_first=True, dtype=float)], axis=1))
groups = pd.factorize(uf)[0]

label = dict(zip(var["variable"], var["label"]))
domain = dict(zip(var["variable"], var["domain"]))
rows, wrows = [], []
z95 = norm.ppf(0.975)
for site in sm.config["asr"]["sites"]:
    s = oe[oe["site"] == site].set_index("mun").reindex(X.index)
    y, offset = s["observed"].to_numpy(), np.log(s["expected"].to_numpy())
    res = smapi.NegativeBinomial(y, design, offset=offset).fit(
        disp=0, maxiter=500, method="bfgs", cov_type="cluster", cov_kwds={"groups": groups})
    b = res.params[mix]
    V = res.cov_params().loc[mix, mix].to_numpy()
    psi, se = b.sum(), float(np.sqrt(np.ones(len(mix)) @ V @ np.ones(len(mix))))
    p = 2 * norm.sf(abs(psi / se))
    pos, neg = b[b > 0].sum(), b[b < 0].sum()
    rows.append(dict(site=site, n=n, deaths=int(y.sum()), quantiles=q, psi=psi, se=se,
                     rr_quantile=np.exp(psi), rr_quantile_lo=np.exp(psi - z95 * se), rr_quantile_hi=np.exp(psi + z95 * se),
                     rr_full=np.exp((q - 1) * psi), rr_full_lo=np.exp((q - 1) * (psi - z95 * se)),
                     rr_full_hi=np.exp((q - 1) * (psi + z95 * se)), p=p, psi_pos=pos, psi_neg=neg,
                     alpha=res.params["alpha"], converged=bool(res.mle_retvals.get("converged", True))))
    for v in mix:
        direction = "positive" if b[v] > 0 else "negative"
        wrows.append(dict(site=site, exposure=v, label=label[v], domain=domain[v], reversed=v in reverse,
                          beta=b[v], direction=direction, weight=b[v] / (pos if b[v] > 0 else neg)))
    print(f"{site}: RR per quantile {np.exp(psi):.3f} ({np.exp(psi - z95 * se):.3f}-{np.exp(psi + z95 * se):.3f}), "
          f"psi+ {pos:.3f}, psi- {neg:.3f}", file=sys.stderr)

out = pd.DataFrame(rows)
out["q_bh"] = multipletests(out["p"], method="fdr_bh")[1]
if not out["converged"].all():
    raise RuntimeError("models did not converge: " + ", ".join(out.loc[~out["converged"], "site"]))
out.to_csv(sm.output.table, sep="\t", index=False, float_format="%.5g")
pd.DataFrame(wrows).to_csv(sm.output.weights, sep="\t", index=False, float_format="%.5g")
print(f"{n} municipalities; mixture of {len(mix)} exposures ({len(reverse)} reversed); covariates {covs}",
      file=sys.stderr)
