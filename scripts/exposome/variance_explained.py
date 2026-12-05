"""Variance of municipal cancer mortality explained by the exposome, by state and by death-certificate indicators.

Snakemake script. Analysis 3 of Patel, Ioannidis & Manrai (Nat Med 2026), adapted: how much of the between-
municipality variation in mortality does a single exposure explain, how much the whole exposome together
("poly-exposome"), compared with geography (state) and registration quality (death-certificate indicators)?

Outcome: observed deaths per municipality and site 2015-2024 with log(expected deaths) as offset (indirect age-sex
standardisation; same data and exposure coding as the ExWAS: log(1 + x) for `exwas.log_variables`, z-scores).
Model: negative binomial (NB2). Its over-dispersion alpha is the variance of the municipalities' true relative
risk beyond Poisson noise (gamma frailty), so the share of variance explained by a set of predictors is

    R2 = 1 - alpha(set) / alpha(null),    null = intercept only.

This measures only the systematic part: Poisson noise of small municipalities cannot be explained and is not in
the denominator. Out-of-sample R2 (cross-validation): coefficients fitted without the held-out municipalities, their
linear predictor fixed, alpha estimated by maximum likelihood on the out-of-fold predictions of all municipalities
(the null model is cross-validated the same way). R2 < 0 = worse than the national mean. Schemes (config
`variance_explained`): `in_sample`, `random` (K folds, fixed seed) and `leave_one_state_out` (only for sets
without state effects: does the association transfer to an unseen state?).

Predictor sets: State (UF fixed effects), Certificate (`exwas.adjust`), State + certificate, each single exposure
alone, each domain, the exposome (all exposures), exposome + certificate, exposome + state + certificate. Each
single exposure is also added to State + certificate (`added_to`); there R2 is the gain over that base.

Outputs: results/variance_explained.tsv (site, set, kind, domain, added_to, scheme, n_params, alpha_null, alpha,
r2); log with the timing.
"""
import os
import sys
import time
import warnings

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"      # one BLAS thread per worker process (the pool already uses every core given)
from multiprocessing import Pool

import numpy as np
import pandas as pd
import statsmodels.api as smapi
from scipy.optimize import minimize_scalar
from scipy.special import gammaln

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
warnings.simplefilter("ignore")
cfg = sm.config["variance_explained"]
ecfg = sm.config["exwas"]

oe = pd.read_csv(sm.input.observed, sep="\t", dtype={"mun": str})
X = pd.read_csv(sm.input.matrix, sep="\t", dtype={"mun": str, "uf": str}).set_index("mun")
var = pd.read_csv(sm.input.variables, sep="\t")
adjust = list(ecfg["adjust"])
exposures = [v for v in var["variable"] if v not in adjust]
domain = dict(zip(var["variable"], var["domain"]))
X = X.dropna(subset=exposures + adjust)
Z = X[exposures + adjust].copy()
for v in ecfg["log_variables"]:
    Z[v] = np.log1p(Z[v])
Z = (Z - Z.mean()) / Z.std()
uf = X["uf"].to_numpy()
UF = pd.get_dummies(X["uf"], prefix="uf", drop_first=True, dtype=float)
n = len(X)

rng = np.random.default_rng(int(cfg["seed"]))
folds = {"random": rng.permutation(np.arange(n) % int(cfg["folds"]))}
folds["leave_one_state_out"] = pd.factorize(uf)[0]

# Predictor sets: name -> (columns, kind, domain, added_to, uses state)
base_sets = {
    "State": (list(UF.columns), "baseline", "", "", True),
    "Certificate": (adjust, "baseline", "", "", False),
    "State + certificate": (list(UF.columns) + adjust, "baseline", "", "", True),
}
sets = dict(base_sets)
for e in exposures:
    sets[e] = ([e], "single", domain[e], "", False)
    sets[f"{e} | state + certificate"] = ([e] + list(UF.columns) + adjust, "single", domain[e],
                                          "State + certificate", True)
for d in dict.fromkeys(domain[e] for e in exposures):
    sets[d] = ([e for e in exposures if domain[e] == d], "domain", d, "", False)
sets["Exposome"] = (exposures, "exposome", "", "", False)
sets["Exposome + certificate"] = (exposures + adjust, "exposome", "", "", False)
sets["Exposome + state + certificate"] = (exposures + list(UF.columns) + adjust, "exposome", "", "", True)
D = pd.concat([Z, UF], axis=1)


def nb_loglik_alpha(y, mu):
    """Maximum-likelihood NB2 alpha for fixed means mu."""
    def nll(log_a):
        a = np.exp(log_a)
        r = 1 / a
        return -np.sum(gammaln(y + r) - gammaln(r) - gammaln(y + 1) + r * np.log(r / (r + mu)) + y * np.log(mu / (r + mu)))
    return float(np.exp(minimize_scalar(nll, bounds=(-15, 3), method="bounded").x))


def linear_predictor(y, offset, cols, train, test):
    """Fit NB2 on `train`, return the linear predictor (without offset) on `test`."""
    A = np.column_stack([np.ones(n), D[cols].to_numpy()]) if cols else np.ones((n, 1))
    # Columns constant in the training set (a state dummy whose only municipalities are held out, e.g. the
    # Federal District) cannot be estimated: dropped, i.e. coefficient 0 for the held-out rows
    keep = np.r_[True, A[train][:, 1:].std(axis=0) > 0]
    A = A[:, keep]
    res = smapi.NegativeBinomial(y[train], A[train], offset=offset[train]).fit(disp=0, method="bfgs", maxiter=500)
    return A[test] @ res.params[:-1], bool(res.mle_retvals.get("converged", True))


def alpha_for(y, offset, cols, scheme):
    eta, ok = np.empty(n), True
    if scheme == "in_sample":
        eta[:], ok = linear_predictor(y, offset, cols, np.arange(n), np.arange(n))
    else:
        for f in np.unique(folds[scheme]):
            test = folds[scheme] == f
            eta[test], c = linear_predictor(y, offset, cols, ~test, test)
            ok &= c
    return nb_loglik_alpha(y, np.exp(offset + eta)), ok


def task(args):
    site, name, scheme = args
    s = oe[oe["site"] == site].set_index("mun").reindex(X.index)
    y, offset = s["observed"].to_numpy(), np.log(s["expected"].to_numpy())
    cols = sets[name][0] if name != "null" else []
    a, ok = alpha_for(y, offset, cols, scheme)
    return dict(site=site, set=name, scheme=scheme, alpha=a, converged=ok, deaths=int(y.sum()))


schemes = cfg["schemes"]
jobs = []
for site in sm.config["asr"]["sites"]:
    for scheme in schemes:
        jobs.append((site, "null", scheme))
        for name, (cols, kind, dom, added, uses_state) in sets.items():
            if scheme == "leave_one_state_out" and uses_state:
                continue      # state effects cannot be predicted for an unseen state
            jobs.append((site, name, scheme))
t0 = time.time()
with Pool(sm.threads) as pool:
    out = pd.DataFrame(pool.map(task, jobs, chunksize=4))
print(f"{len(jobs)} fits x folds in {time.time() - t0:.0f} s", file=sys.stderr)

null = out[out["set"] == "null"].set_index(["site", "scheme"])["alpha"]
res = out[out["set"] != "null"].copy()
res["alpha_null"] = [null[(s, c)] for s, c in zip(res["site"], res["scheme"])]
res["r2"] = 1 - res["alpha"] / res["alpha_null"]
res["kind"] = res["set"].map(lambda k: sets[k][1])
res["domain"] = res["set"].map(lambda k: sets[k][2])
res["added_to"] = res["set"].map(lambda k: sets[k][3])
res["n_params"] = res["set"].map(lambda k: len(sets[k][0]))
# Single exposure added to a base: R2 = gain over the base in the same scheme
base_r2 = res[res["set"].isin(base_sets)].set_index(["site", "scheme", "set"])["r2"]
added = res["added_to"] != ""
res.loc[added, "r2"] = res.loc[added, "r2"].to_numpy() - np.array(
    [base_r2[(s, c, b)] for s, c, b in res.loc[added, ["site", "scheme", "added_to"]].itertuples(index=False)])
res.loc[added, "set"] = res.loc[added, "set"].str.replace(" | state + certificate", "", regex=False)
res["n"] = n
cols = ["site", "set", "kind", "domain", "added_to", "scheme", "n", "deaths", "n_params", "alpha_null", "alpha",
        "r2", "converged"]
res[cols].to_csv(sm.output.table, sep="\t", index=False, float_format="%.5g")
if not res["converged"].all():
    print("NOT CONVERGED:\n" + res.loc[~res["converged"], ["site", "set", "scheme"]].to_string(), file=sys.stderr)
print(res[(res["kind"] != "single")].pivot_table(index="set", columns="scheme", values="r2", aggfunc="median")
      .round(3).to_string(), file=sys.stderr)
