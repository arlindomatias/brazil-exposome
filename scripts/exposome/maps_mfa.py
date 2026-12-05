"""Multiple factor analysis (MFA) of the variables drawn on the maps, one per census year, decomposed into the
variation between and within states (Snakemake script).

Data preparation (shared helpers in weighted_pca.py; the former PCA, removed 2026-12-05, used the same): variables of the maps
(map_variables.py) with values for at least `maps.mfa.min_coverage` of the municipalities, weighted mid-percentile
ranks with the row weights of config `maps.mfa.weight`, weighted z-scores, iterative weighted PCA imputation, z-scores
again; `maps.mfa.supplementary` (brown share) projected only. Groups = map sets (config `maps.correlation.group_labels`,
renamed/merged with `maps.mfa.rename_groups`: altitude joins climate).

MFA (Escofier & Pages 1994): the PCA of each group gives its first eigenvalue lambda1_g; every variable of group g gets
column weight 1 / lambda1_g, so each group's largest axis of variation has inertia 1 and no group dominates the first
global axis because it has more (or more redundant) variables. The global analysis is the weighted PCA of the
column-weighted table X. Decomposition by state (first 2 digits of the municipality code), same column weights:
- total: X;
- between states: each row replaced by its state's weighted mean (rank <= number of states - 1);
- within states: X minus that mean (what varies among municipalities of the same state).
Total inertia = between + within (reported overall and per group: share of each group's inertia between states).
For each analysis: eigenvalues; loadings = weighted correlation of each variable (its column in that analysis) with
the component scores; variable contribution = squared eigenvector x 100 and group contribution = sum over its
variables; component scores standardised to weighted SD 1 (between scores are the state's value for every
municipality); RV coefficients between groups (similarity of the configurations of municipalities each group
induces, 0-1). Signs: the reference year's (`maps.mfa.reference`) total analysis has each component oriented with its
largest loading positive; every other analysis is oriented by its most similar reference component (Tucker
congruence on common variables); the most similar total component of the same year and its congruence are reported.
Outputs: results/maps_mfa_{eigenvalues,groups,loadings,rv,scores}.tsv.
"""
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.scriptdir)
from map_variables import map_variables  # noqa: E402
from weighted_pca import congruence, eig, impute, standardise, wcorr, weighted_rank  # noqa: E402

pcfg = sm.config["maps"]["mfa"]
cfg = sm.config["maps"]["mfa"]
years = [int(y) for y in sm.params.years]
order, group_of, short = map_variables(sm.config)
group_of = {v: cfg.get("rename_groups", {}).get(g, g) for v, g in group_of.items()}
supp = list(pcfg.get("supplementary", []))
K = int(cfg["components"])
analyses = list(cfg["analyses"])
ref_year = int(pcfg["reference"]["year"])

long = pd.read_csv(sm.input.exposome, sep="\t", dtype={"mun": str})
long = long[long["variable"].isin(order) & long["year"].isin(years)]
pop = pd.read_csv(sm.input.population, sep="\t", dtype={"mun": str}, usecols=["mun", "year", "population"])
pop = pop[pop["year"].isin(years)].groupby(["year", "mun"])["population"].sum()


def state_mean(m, strata, w):
    """Each row replaced by the weighted mean of its stratum."""
    out = np.empty_like(m)
    for s in np.unique(strata):
        i = strata == s
        out[i] = (w[i] @ m[i]) / w[i].sum()
    return out


def rv(a, b, w):
    """RV coefficient of two column blocks (rows weighted)."""
    cab = (a * w[:, None]).T @ b
    caa = (a * w[:, None]).T @ a
    cbb = (b * w[:, None]).T @ b
    return float((cab ** 2).sum() / np.sqrt((caa ** 2).sum() * (cbb ** 2).sum()))


res = {}
for y in years:
    wide = long[long["year"] == y].pivot(index="mun", columns="variable", values="value")
    muns = pop.loc[y].index.sort_values()
    wide = wide.reindex(index=muns)
    cover = wide.notna().mean()
    present = [v for v in order if v in wide.columns and cover.get(v, 0) >= float(pcfg["min_coverage"])]
    active = [v for v in present if v not in supp]
    sup = [v for v in present if v in supp]
    p = pop.loc[y].reindex(muns).to_numpy(dtype=float)
    w_all = {"none": np.ones_like(p), "sqrt_population": np.sqrt(p), "population": p}[cfg["weight"]]
    x = wide[active].to_numpy(dtype=float)
    keep = np.isnan(x).mean(axis=1) <= float(pcfg["max_missing"])
    x, w, mk = x[keep], w_all[keep] / w_all[keep].sum(), muns[keep]
    strata = np.array([m[:2] for m in mk])
    z = standardise(np.column_stack([weighted_rank(x[:, j], w) for j in range(x.shape[1])]), w)
    n_missing = int(np.isnan(z).sum())
    z, iters = impute(z, w, pcfg["impute_components"], pcfg["max_iter"], pcfg["tol"])
    z = standardise(z, w)
    groups = list(dict.fromkeys(group_of[v] for v in active))
    gidx = {g: [j for j, v in enumerate(active) if group_of[v] == g] for g in groups}
    lam1 = {g: eig(z[:, gidx[g]], w)[0][0] for g in groups}
    colw = np.array([1 / lam1[group_of[v]] for v in active])
    X = z * np.sqrt(colw)
    B = state_mean(X, strata, w)
    mats = {"total": X, "between": B, "within": X - B}
    zs_sup = {}
    for v in sup:
        r = weighted_rank(wide.loc[mk, v].to_numpy(dtype=float), w)
        ok = ~np.isnan(r)
        zt = np.where(ok, r, np.nan)
        zb = np.full(len(r), np.nan)
        zb[ok] = state_mean(r[ok][:, None], strata[ok], w[ok])[:, 0]
        zs_sup[v] = {"total": zt, "between": zb, "within": zt - zb}
    inertia = {a: float(w @ (m ** 2).sum(axis=1)) for a, m in mats.items()}
    ginert = {a: {g: float(w @ (m[:, gidx[g]] ** 2).sum(axis=1)) for g in groups} for a, m in mats.items()}
    out = dict(active=active, sup=sup, groups=groups, gidx=gidx, lam1=lam1, muns=mk, inertia=inertia,
               ginert=ginert, n_missing=n_missing, cells=z.size, an={})
    for a in analyses:
        m = mats[a]
        vals, vecs = eig(m, w)
        nz = int((vals > 1e-10 * vals[0]).sum())
        sc = m @ vecs[:, :K] / np.sqrt(vals[:K])
        load = np.array([[wcorr(m[:, j], sc[:, k], w) for k in range(K)] for j in range(len(active))])
        sload = np.array([[wcorr(zs_sup[v][a], sc[:, k], w) for k in range(K)] for v in sup]).reshape(len(sup), K)
        out["an"][a] = dict(vals=vals[:nz], vecs=vecs, scores=sc, load=load, sload=sload)
        gc = {g: 100 * (vecs[gidx[g], :K] ** 2).sum(axis=0) for g in groups}
        print(f"{y} {a}: inertia {inertia[a]:.2f} ({100 * inertia[a] / inertia['total']:.1f}% of total), "
              f"variance % dims 1-3 {np.round(100 * vals[:3] / vals[:nz].sum(), 1).tolist()}; group contribution "
              f"dim1 " + ", ".join(f"{g} {gc[g][0]:.0f}%" for g in groups), file=sys.stderr)
    out["rv"] = {a: {(g, h): rv(mats[a][:, gidx[g]], mats[a][:, gidx[h]], w) for g in groups for h in groups}
                 for a in analyses}
    res[y] = out
    print(f"{y}: {len(active)} active variables in {len(groups)} groups (first eigenvalues "
          + ", ".join(f"{g} {lam1[g]:.2f}" for g in groups) + f"); {len(mk)} municipalities; imputed "
          f"{100 * n_missing / z.size:.2f}% in {iters} iterations", file=sys.stderr)


def flip(an, k):
    an["vecs"][:, k] *= -1
    an["scores"][:, k] *= -1
    an["load"][:, k] *= -1
    an["sload"][:, k] *= -1


ref = res[ref_year]["an"]["total"]
for k in range(K):
    if ref["load"][np.argmax(np.abs(ref["load"][:, k])), k] < 0:
        flip(ref, k)
ref_active = res[ref_year]["active"]
for y, out in res.items():
    common = [v for v in out["active"] if v in ref_active]
    ia, ib = [out["active"].index(v) for v in common], [ref_active.index(v) for v in common]
    for a, an in out["an"].items():
        if (y, a) == (ref_year, "total"):
            continue
        for k in range(K):
            phis = [congruence(an["load"][ia, k], ref["load"][ib, m]) for m in range(K)]
            if phis[int(np.argmax(np.abs(phis)))] < 0:
                flip(an, k)

eig_rows, grp_rows, load_rows, rv_rows, score_frames = [], [], [], [], []
for y, out in res.items():
    tot = out["an"]["total"]
    for a, an in out["an"].items():
        for k in range(K):
            phis = [congruence(an["load"][:, k], tot["load"][:, m]) for m in range(K)]
            best = int(np.argmax(np.abs(phis)))
            eig_rows.append({"year": y, "analysis": a, "component": k + 1, "eigenvalue": an["vals"][k],
                             "variance_pct": 100 * an["vals"][k] / an["vals"].sum(),
                             "cumulative_pct": 100 * an["vals"][:k + 1].sum() / an["vals"].sum(),
                             "inertia_share_pct": 100 * out["inertia"][a] / out["inertia"]["total"],
                             "closest_total_component": best + 1, "congruence_closest": phis[best],
                             "n_active": len(out["active"]), "n_municipalities": len(out["muns"]),
                             "imputed_pct": 100 * out["n_missing"] / out["cells"]})
            for g in out["groups"]:
                grp_rows.append({"year": y, "analysis": a, "component": k + 1, "group": g,
                                 "contribution_pct": 100 * (an["vecs"][out["gidx"][g], k] ** 2).sum(),
                                 "n_variables": len(out["gidx"][g]),
                                 "variables": ",".join(out["active"][j] for j in out["gidx"][g]),
                                 "first_eigenvalue": out["lam1"][g], "column_weight": 1 / out["lam1"][g],
                                 "between_share_pct": 100 * out["ginert"]["between"][g] / out["ginert"]["total"][g]})
            for j, v in enumerate(out["active"]):
                load_rows.append({"year": y, "analysis": a, "component": k + 1, "variable": v, "group": group_of[v],
                                  "label": short[v], "role": "active", "loading": an["load"][j, k],
                                  "contribution_pct": 100 * an["vecs"][j, k] ** 2})
            for j, v in enumerate(out["sup"]):
                load_rows.append({"year": y, "analysis": a, "component": k + 1, "variable": v, "group": group_of[v],
                                  "label": short[v], "role": "supplementary", "loading": an["sload"][j, k],
                                  "contribution_pct": np.nan})
        for (g, h), r in out["rv"][a].items():
            rv_rows.append({"year": y, "analysis": a, "group1": g, "group2": h, "rv": r})
        sc = pd.DataFrame(an["scores"], columns=[f"dim{k + 1}" for k in range(K)])
        sc.insert(0, "mun", out["muns"])
        sc.insert(1, "year", y)
        sc.insert(2, "analysis", a)
        score_frames.append(sc)

pd.DataFrame(eig_rows).to_csv(sm.output.eigenvalues, sep="\t", index=False, float_format="%.6g")
pd.DataFrame(grp_rows).to_csv(sm.output.groups, sep="\t", index=False, float_format="%.6g")
pd.DataFrame(load_rows).to_csv(sm.output.loadings, sep="\t", index=False, float_format="%.6g")
pd.DataFrame(rv_rows).to_csv(sm.output.rv, sep="\t", index=False, float_format="%.6g")
pd.concat(score_frames).to_csv(sm.output.scores, sep="\t", index=False, float_format="%.5g")
L = pd.DataFrame(load_rows)
for (y, a, k), g in L[L["role"] == "active"].groupby(["year", "analysis", "component"], sort=False):
    top = g.reindex(g["loading"].abs().sort_values(ascending=False).index).head(6)
    print(f"{y} {a} dim{k}: " + ", ".join(f"{r.label} {r.loading:+.2f}" for r in top.itertuples()), file=sys.stderr)
for y, out in res.items():
    print(f"{y} between-state share of group inertia: " + ", ".join(
        f"{g} {100 * out['ginert']['between'][g] / out['ginert']['total'][g]:.0f}%" for g in out["groups"]),
        file=sys.stderr)
