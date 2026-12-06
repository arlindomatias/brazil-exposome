"""Mixture analysis of the change ExWAS: quantile g-computation (Snakemake script).

User request 2026-12-06 ("misturas"), adapted from the cancer project (qgcomp; Keil et al., EHP 2020). The single-
exposure ExWAS cannot separate correlated exposures (poverty, illiteracy, sanitation, income, schooling and formal
work move together); qgcomp gives the joint effect of a block and the weight of each member. Same design as the
change ExWAS (scripts/outcomes/change_design.py: binomial model of O2 / (O1 + O2), offset log(E2 / E1), adjuster change
and state fixed effects, state-clustered covariance). Each exposure of a set (config `outcomes.mixtures.sets`) is cut
into `quantiles` groups scored 0 .. q - 1 over the municipalities of the model; exposures listed in
`outcomes.mixtures.reverse` are reversed first, so that higher = more deprivation / less health-care supply (my
choice: otherwise favourable and unfavourable members cancel in the sum). All members enter one model:
  psi = sum of their coefficients -> RR of the change when every member rises by one quantile (exp(psi)), 95% CI
  from the clustered covariance (1' V 1);
  weights (linear qgcomp without bootstrap): positive members' coefficient / sum of the positive coefficients, and the
  same for the negative ones (sign kept); partial effects = the two sums.
Complete cases over the members of the set (the exposures have >= 90% coverage).

Output: <mixtures>.tsv (outcome, set, n, members, psi_rr, psi_lo, psi_hi, p, positive_sum_rr, negative_sum_rr) and
<weights>.tsv (outcome, set, exposure, label, reversed, coef, rr_per_quantile, weight).
"""
import sys
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as smapi
from scipy.stats import norm

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.scriptdir)
import change_design as cd  # noqa: E402

warnings.simplefilter("ignore")
cfg, outcomes, exposures, (short, group_of) = cd.load(sm)
mcfg = cfg["mixtures"]
Q = int(mcfg["quantiles"])
REV = set(mcfg.get("reverse", []))
sets = {}
for name, members in mcfg["sets"].items():
    sets[name] = [e for e in exposures] if members == "all" else [e for e in members if e in exposures]
    missing = [] if members == "all" else [e for e in members if e not in exposures]
    if missing:
        print(f"set {name}: not in the analysis exposures (coverage / mapping): {missing}", file=sys.stderr)


def quantize(x):
    return np.floor(x.rank(pct=True, method="average") * Q - 1e-9).clip(0, Q - 1)


rows, wrows = [], []
for o, d0 in outcomes.items():
    for sname, mem in sets.items():
        E = pd.DataFrame({e: exposures[e][0].reindex(d0.index) * (-1 if e in REV else 1) for e in mem})
        ok = E.notna().all(axis=1)
        d, E = d0[ok], E[ok]
        Qx = E.apply(quantize)
        Qx = Qx.loc[:, Qx.std() > 0]
        X = pd.concat([pd.Series(1.0, index=d.index, name="const"), cd.z(d["adj"]).rename("adj"),
                       pd.get_dummies(d["uf"], prefix="uf", drop_first=True, dtype=float), Qx], axis=1)
        X = X.loc[:, (X.std() > 0) | (X.columns == "const")]
        try:
            r = smapi.GLM(np.column_stack([d["y2"], d["n"] - d["y2"]]), X, family=smapi.families.Binomial(),
                          offset=d["off"].to_numpy()).fit(cov_type="cluster",
                                                          cov_kwds={"groups": pd.factorize(d["uf"])[0]}, maxiter=200)
        except (np.linalg.LinAlgError, ValueError) as err:
            print(f"{o} {sname}: {err}", file=sys.stderr)
            continue
        cols = list(Qx.columns)
        b = r.params[cols]
        V = r.cov_params().loc[cols, cols].to_numpy()
        psi, se = b.sum(), float(np.sqrt(np.ones(len(cols)) @ V @ np.ones(len(cols))))
        pos, neg = b[b > 0].sum(), b[b < 0].sum()
        rows.append(dict(outcome=o, set=sname, n=len(d), members=len(cols), psi_rr=np.exp(psi),
                         psi_lo=np.exp(psi - 1.96 * se), psi_hi=np.exp(psi + 1.96 * se), p=2 * norm.sf(abs(psi / se)),
                         positive_sum_rr=np.exp(pos), negative_sum_rr=np.exp(neg)))
        for e, c in b.items():
            wrows.append(dict(outcome=o, set=sname, exposure=e, label=short.get(e, e), reversed=e in REV, coef=c,
                              rr_per_quantile=np.exp(c),
                              weight=(c / pos if c > 0 else -c / neg) if c != 0 else 0.0))
        top = b.sort_values(ascending=False)
        print(f"{o} / {sname}: n {len(d)}, psi RR {np.exp(psi):.2f} [{np.exp(psi - 1.96 * se):.2f}-"
              f"{np.exp(psi + 1.96 * se):.2f}], positive {np.exp(pos):.2f}, negative {np.exp(neg):.2f}; top + "
              + ", ".join(f"{e} {c / pos:.2f}" for e, c in top.head(3).items() if c > 0), file=sys.stderr)
pd.DataFrame(rows).to_csv(sm.output.mixtures, sep="\t", index=False, float_format="%.5g")
pd.DataFrame(wrows).to_csv(sm.output.weights, sep="\t", index=False, float_format="%.5g")
