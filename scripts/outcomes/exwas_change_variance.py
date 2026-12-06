"""Variance of the change of the outcomes explained by the exposome, by state and by the registration adjuster
(Snakemake script).

User request 2026-12-06 ("variância explicada"), adapted from the cancer project (scripts/exposome/variance_explained.py,
git 5b7073a; after Patel, Ioannidis & Manrai, Nat Med 2026, analysis 3). Same design as the change ExWAS
(scripts/outcomes/change_design.py): O2 out of O1 + O2 per municipality, offset log(E2 / E1). Model: beta-binomial,
logit p = offset + predictors. Its intra-class correlation rho is the variance of the municipalities' true change
beyond binomial noise (Var(p) = rho p (1 - p)), so the share of that variance explained by a set of predictors is

    R2 = 1 - rho(set) / rho(null),    null = intercept + offset.

Only the systematic part counts: binomial noise of small municipalities is not in the denominator. The coefficients
are those of the binomial GLM (consistent for the mean); rho is then estimated by maximum likelihood with the linear
predictor fixed (my choice, faster than the full beta-binomial fit; as the cancer project's out-of-sample step).
Schemes (config `outcomes.variance_explained`): in_sample; random (K folds, fixed seed: coefficients without the
held-out municipalities, rho on all out-of-fold predictions; the null is cross-validated the same way, R2 < 0 = worse
than the national mean); leave_one_state_out (sets without state effects only, not for single exposures: does the
association transfer to an unseen state?).
Missing exposure values (coverage >= 0.9) are set to the mean (z = 0) in the multi-exposure sets (my choice); single
exposures use the municipalities with a value.

Predictor sets: State (fixed effects), Adjuster (change of % ill-defined deaths / all-cause admission O/E), State +
adjuster, each exposome group (map set) alone, Exposome (all exposures), Exposome + adjuster, Exposome + state +
adjuster; each single exposure alone and added to State + adjuster (`added_to`: R2 is then the gain over that base).

Output: <variance>.tsv (outcome, set, kind, group, added_to, scheme, n, n_params, rho_null, rho, r2).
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
from scipy.optimize import minimize_scalar  # noqa: E402
from scipy.special import expit, gammaln  # noqa: E402

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.scriptdir)
import change_design as cd  # noqa: E402

warnings.simplefilter("ignore")
cfg, outcomes, exposures, (short, group_of) = cd.load(sm)
vcfg = cfg["variance_explained"]
K, SEED = int(vcfg["folds"]), int(vcfg["seed"])


def rho_ml(y, n, p):
    """ML intra-class correlation of a beta-binomial with fixed means p."""
    p = np.clip(p, 1e-9, 1 - 1e-9)

    def nll(lt):
        th = np.exp(lt)
        a, b = p * th, (1 - p) * th
        return -np.sum(gammaln(y + a) + gammaln(n - y + b) - gammaln(n + th) - gammaln(a) - gammaln(b) + gammaln(th))

    r = minimize_scalar(nll, bounds=(-5, 20), method="bounded")
    return 1 / (1 + np.exp(r.x))


def fit_predict(d, X, train, test):
    m = smapi.GLM(np.column_stack([d["y2"][train], (d["n"] - d["y2"])[train]]), X[train],
                  family=smapi.families.Binomial(), offset=d["off"][train]).fit(maxiter=100)
    return expit(X[test] @ m.params + d["off"][test])


def r2_scheme(d, X, folds):
    """rho of the set and of the null (intercept) for a fold vector (None = in sample)."""
    n = len(d["y2"])
    one = np.ones((n, 1))
    out = {}
    for nm, A in (("set", X), ("null", one)):
        if folds is None:
            p = fit_predict(d, A, np.ones(n, bool), np.ones(n, bool))
        else:
            p = np.empty(n)
            for f in np.unique(folds):
                te = folds == f
                p[te] = fit_predict(d, A, ~te, te)
        out[nm] = rho_ml(d["y2"], d["n"], p)
    return out["null"], out["set"]


def run(name):
    d0 = outcomes[name]
    idx = d0.index
    UF = pd.get_dummies(d0["uf"], prefix="uf", drop_first=True, dtype=float)
    adj = cd.z(d0["adj"]).rename("adj")
    E = pd.DataFrame({e: x.reindex(idx) for e, (x, _, _) in exposures.items()}).fillna(0.0)
    groups = {}
    for e in E.columns:
        groups.setdefault(group_of.get(e, "Other"), []).append(e)
    sets = {"State": (UF, "baseline", "", "", True), "Adjuster": (adj.to_frame(), "baseline", "", "", False),
            "State + adjuster": (pd.concat([UF, adj], axis=1), "baseline", "", "", True)}
    for g, cols in groups.items():
        sets[f"Group: {g}"] = (E[cols], "group", g, "", False)
    sets["Exposome"] = (E, "exposome", "", "", False)
    sets["Exposome + adjuster"] = (pd.concat([E, adj], axis=1), "exposome", "", "", False)
    sets["Exposome + state + adjuster"] = (pd.concat([E, UF, adj], axis=1), "exposome", "", "", True)
    rng = np.random.default_rng(SEED)
    rand = rng.permutation(np.arange(len(idx)) % K)
    loso = pd.factorize(d0["uf"])[0]
    rows = []

    def add(label, X, kind, grp, added_to, state, d, rf, lf, singles=False, base_r2=None):
        A = np.column_stack([np.ones(len(X)), X.to_numpy()])
        schemes = [("in_sample", None), ("random", rf)] + ([] if (state or singles) else [("leave_one_state_out", lf)])
        for sch, folds in schemes:
            try:
                rn, rs = r2_scheme(d, A, folds)
            except (np.linalg.LinAlgError, ValueError) as err:
                print(f"{name} {label} {sch}: {err}", file=sys.stderr)
                continue
            r2 = 1 - rs / rn
            if base_r2 is not None:
                r2 -= base_r2.get(sch, np.nan)
            rows.append(dict(outcome=name, set=label, kind=kind, group=grp, added_to=added_to, scheme=sch, n=len(X),
                             n_params=A.shape[1], rho_null=rn, rho=rs, r2=r2))

    dall = {k: d0[k].to_numpy(dtype=float) for k in ("y2", "n", "off")}
    for label, (X, kind, grp, added_to, state) in sets.items():
        add(label, X, kind, grp, added_to, state, dall, rand, loso)
    base = {r["scheme"]: r["r2"] for r in rows if r["set"] == "State + adjuster"}
    for e, (x, _, _) in exposures.items():
        ok = x.reindex(idx).notna().to_numpy()
        d = {k: v[ok] for k, v in dall.items()}
        xe = x.reindex(idx)[ok].rename(e).to_frame()
        add(e, xe, "single", group_of.get(e, ""), "", False, d, rand[ok], loso[ok], singles=True)
        Xb = pd.concat([UF[ok], adj[ok], xe], axis=1)
        # gain over State + adjuster fitted on the same municipalities
        bl = {}
        Ab = np.column_stack([np.ones(ok.sum()), pd.concat([UF[ok], adj[ok]], axis=1).to_numpy()])
        for sch, folds in (("in_sample", None), ("random", rand[ok])):
            rn, rs = r2_scheme(d, Ab, folds)
            bl[sch] = 1 - rs / rn
        add(e, Xb, "single", group_of.get(e, ""), "State + adjuster", True, d, rand[ok], loso[ok], singles=True,
            base_r2=bl)
    out = pd.DataFrame(rows)
    m = out[(out["scheme"] == "random") & out["kind"].isin(["baseline", "exposome"])].set_index("set")["r2"]
    print(f"{name}: rho_null {out['rho_null'].iloc[0]:.4f}; cross-validated R2 " +
          ", ".join(f"{k} {v:.2f}" for k, v in m.items()), file=sys.stderr)
    return out


with Pool(int(sm.threads)) as pool:
    parts = pool.map(run, list(outcomes))
res = pd.concat(parts)
res.to_csv(sm.output[0], sep="\t", index=False, float_format="%.5g")
