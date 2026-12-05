"""Weighted principal component analysis of the variables drawn on the maps, one per census year (Snakemake script).

Variables: those of the municipal maps (scripts/exposome/map_variables.py: config `maps.grids` + mean altitude) that
have values for at least config `maps.pca.min_coverage` of the municipalities in that year, read from
results/exposome_long.tsv. Variables in config `maps.pca.supplementary` (brown share: almost the complement of the
other colour-or-race shares) do not build the components; their correlation with each component is reported.

Three versions per year, config `maps.pca.weights` (municipality weights w, normalised to sum 1):
- none: every municipality counts once (the municipality is the unit: "how do places differ");
- sqrt_population: square root of the POPSVS population of the census year (compromise);
- population: population (the resident is the unit: "how does the exposome vary for the average Brazilian").
Kish's effective number of municipalities, (sum w)^2 / sum w^2, measures how few municipalities dominate.

Steps of each version:
1. Weighted mid-percentile rank of each variable among the municipalities with a value: share of the weight below
   the value plus half the weight of the tied values (ordinary ranks when unweighted). Ranks make the PCA a
   Spearman-type analysis (skewed variables such as density or mining area do not dominate) and use the version's
   weights, so with population weights a value is "share of the population living in municipalities with a lower
   value". Then standardised with the weighted mean and SD.
2. Municipalities missing more than `max_missing` of the active variables are left out; remaining missing values are
   imputed by iterative (EM) PCA with `impute_components` components and the same weights (the non-regularised
   iterative PCA of missMDA::imputePCA, method "EM": start at the weighted mean, reconstruct the missing cells from
   the leading components, repeat to convergence);
   the completed columns are standardised again.
3. Eigen-decomposition of the weighted correlation matrix Z' W Z. Loadings are reported as correlations between each
   variable and the component (eigenvector x sqrt(eigenvalue)), contributions as squared eigenvector x 100; scores are
   standardised to weighted mean 0, weighted SD 1 (all municipalities, also those with imputed values).
Signs are arbitrary in PCA: the reference version (config `maps.pca.reference`) has each component oriented so that its
largest loading is positive; every other version's component is oriented to a positive Tucker congruence with the
most similar of the reference components (common active variables; components may swap order between versions). Congruence with the unweighted version of the same year is reported
(|phi| >= 0.95: same component; 0.85-0.94: fair similarity; Lorenzo-Seva & ten Berge 2006).
Outputs: results/maps_pca_variance.tsv, results/maps_pca_loadings.tsv, results/maps_pca_scores.tsv.
"""
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.scriptdir)
from map_variables import map_variables  # noqa: E402

cfg = sm.config["maps"]["pca"]
years = [int(y) for y in sm.params.years]
order, group_of, short = map_variables(sm.config)
supp = list(cfg.get("supplementary", []))
K = int(cfg["components"])
ref_year, ref_weight = int(cfg["reference"]["year"]), cfg["reference"]["weight"]

long = pd.read_csv(sm.input.exposome, sep="\t", dtype={"mun": str})
long = long[long["variable"].isin(order) & long["year"].isin(years)]
pop = pd.read_csv(sm.input.population, sep="\t", dtype={"mun": str}, usecols=["mun", "year", "population"])
pop = pop[pop["year"].isin(years)].groupby(["year", "mun"])["population"].sum()


def weighted_rank(x, w):
    """Mid-percentile rank in (0, 1) with weights; NaN stays NaN."""
    out = np.full(len(x), np.nan)
    ok = ~np.isnan(x)
    xv, wv = x[ok], w[ok]
    o = np.argsort(xv, kind="mergesort")
    xs, ws = xv[o], wv[o]
    _, start, counts = np.unique(xs, return_index=True, return_counts=True)
    gw = np.add.reduceat(ws, start)
    mid = (np.cumsum(gw) - gw / 2) / ws.sum()
    r = np.empty(len(xv))
    r[o] = np.repeat(mid, counts)
    out[ok] = r
    return out


def standardise(z, w):
    """Weighted z-scores per column, using the rows with a value."""
    z = z.copy()
    for j in range(z.shape[1]):
        ok = ~np.isnan(z[:, j])
        m = np.average(z[ok, j], weights=w[ok])
        sd = np.sqrt(np.average((z[ok, j] - m) ** 2, weights=w[ok]))
        z[:, j] = (z[:, j] - m) / sd
    return z


def eig(z, w):
    c = (z * w[:, None]).T @ z
    vals, vecs = np.linalg.eigh(c)
    return vals[::-1], vecs[:, ::-1]


def impute(z, w):
    """Iterative PCA imputation (weighted); returns the completed matrix and the number of iterations."""
    miss = np.isnan(z)
    if not miss.any():
        return z, 0
    zc = np.where(miss, 0.0, z)   # 0 = weighted mean of the standardised observed values
    for it in range(1, int(cfg["max_iter"]) + 1):
        mu = w @ zc
        _, vecs = eig(zc - mu, w)
        v = vecs[:, :int(cfg["impute_components"])]
        rec = mu + (zc - mu) @ v @ v.T
        new = np.where(miss, rec, z)
        delta = np.abs(new - zc)[miss].max()
        zc = new
        if delta < float(cfg["tol"]):
            return zc, it
    raise RuntimeError(f"imputation did not converge in {cfg['max_iter']} iterations (last change {delta:.2e})")


def congruence(a, b):
    return float(a @ b / np.sqrt((a @ a) * (b @ b)))


results = {}   # (year, weight) -> dict
for y in years:
    wide = long[long["year"] == y].pivot(index="mun", columns="variable", values="value")
    muns = pop.loc[y].index.sort_values()
    wide = wide.reindex(index=muns)
    cover = wide.notna().mean()
    present = [v for v in order if v in wide.columns and cover.get(v, 0) >= float(cfg["min_coverage"])]
    dropped = [v for v in order if v not in present]
    active = [v for v in present if v not in supp]
    sup = [v for v in present if v in supp]
    print(f"{y}: {len(active)} active, {len(sup)} supplementary; not in this year: {dropped}", file=sys.stderr)
    for wkey in cfg["weights"]:
        p = pop.loc[y].reindex(muns).to_numpy(dtype=float)
        w_all = {"none": np.ones_like(p), "sqrt_population": np.sqrt(p), "population": p}[wkey]
        x = wide[active].to_numpy(dtype=float)
        keep = np.isnan(x).mean(axis=1) <= float(cfg["max_missing"])
        x, w, mk = x[keep], w_all[keep] / w_all[keep].sum(), muns[keep]
        z = np.column_stack([weighted_rank(x[:, j], w) for j in range(x.shape[1])])
        z = standardise(z, w)
        n_missing = int(np.isnan(z).sum())
        zc, iters = impute(z, w)
        zc = standardise(zc, w)
        vals, vecs = eig(zc, w)
        load = vecs * np.sqrt(np.clip(vals, 0, None))
        scores = zc @ vecs[:, :K] / np.sqrt(vals[:K])
        xs = wide.loc[mk, sup].to_numpy(dtype=float)
        sload = np.zeros((len(sup), K))
        for j in range(len(sup)):
            zs = weighted_rank(xs[:, j], w)
            ok = ~np.isnan(zs)
            for k in range(K):
                a, b = zs[ok], scores[ok, k]
                wa = w[ok] / w[ok].sum()
                ca, cb = a - wa @ a, b - wa @ b
                sload[j, k] = (wa @ (ca * cb)) / np.sqrt((wa @ ca ** 2) * (wa @ cb ** 2))
        results[y, wkey] = dict(active=active, sup=sup, vals=vals, vecs=vecs, load=load, scores=scores,
                                sload=sload, muns=mk, n_left_out=int((~keep).sum()), n_missing=n_missing,
                                cells=z.size, iters=iters, kish=1 / (w ** 2).sum(), dropped=dropped)
        print(f"  {wkey}: {len(mk)} municipalities ({(~keep).sum()} left out), Kish n_eff {1 / (w ** 2).sum():,.0f}, "
              f"imputed {n_missing} of {z.size} values ({100 * n_missing / z.size:.1f}%) in {iters} iterations; "
              f"variance % PC1-3 {np.round(100 * vals[:3] / vals.sum(), 1).tolist()}", file=sys.stderr)

# orientation
ref = results[ref_year, ref_weight]
for k in range(K):
    j = np.argmax(np.abs(ref["load"][:, k]))
    if ref["load"][j, k] < 0:
        for key in ("load", "vecs"):
            ref[key][:, k] *= -1
        ref["scores"][:, k] *= -1
        ref["sload"][:, k] *= -1
for (y, wkey), r in results.items():
    if (y, wkey) == (ref_year, ref_weight):
        continue
    common = [v for v in r["active"] if v in ref["active"]]
    ia, ib = [r["active"].index(v) for v in common], [ref["active"].index(v) for v in common]
    for k in range(K):   # components may swap order between versions: orient by the most similar reference one
        phis = [congruence(r["load"][ia, k], ref["load"][ib, m]) for m in range(K)]
        if phis[int(np.argmax(np.abs(phis)))] < 0:
            for key in ("load", "vecs"):
                r[key][:, k] *= -1
            r["scores"][:, k] *= -1
            r["sload"][:, k] *= -1

var_rows, load_rows, score_frames = [], [], []
for (y, wkey), r in results.items():
    base = results[y, "none"]
    total = r["vals"].sum()
    for k in range(K):
        phi = congruence(r["load"][:, k], base["load"][:, k]) if wkey != "none" else 1.0
        best = max(range(K), key=lambda m: abs(congruence(r["load"][:, k], base["load"][:, m])))
        var_rows.append({
            "year": y, "weighting": wkey, "component": k + 1, "eigenvalue": r["vals"][k],
            "variance_pct": 100 * r["vals"][k] / total, "cumulative_pct": 100 * r["vals"][:k + 1].sum() / total,
            "congruence_unweighted": phi, "closest_unweighted_component": best + 1,
            "congruence_closest": congruence(r["load"][:, k], base["load"][:, best]),
            "n_active": len(r["active"]), "n_municipalities": len(r["muns"]),
            "n_left_out": r["n_left_out"], "kish_n_eff": r["kish"],
            "imputed_pct": 100 * r["n_missing"] / r["cells"], "variables_not_in_year": ",".join(r["dropped"])})
        for j, v in enumerate(r["active"]):
            load_rows.append({"year": y, "weighting": wkey, "component": k + 1, "variable": v,
                              "group": group_of[v], "label": short[v], "role": "active",
                              "loading": r["load"][j, k], "contribution_pct": 100 * r["vecs"][j, k] ** 2})
        for j, v in enumerate(r["sup"]):
            load_rows.append({"year": y, "weighting": wkey, "component": k + 1, "variable": v,
                              "group": group_of[v], "label": short[v], "role": "supplementary",
                              "loading": r["sload"][j, k], "contribution_pct": np.nan})
    sc = pd.DataFrame(r["scores"], columns=[f"pc{k + 1}" for k in range(K)])
    sc.insert(0, "mun", r["muns"])
    sc.insert(1, "year", y)
    sc.insert(2, "weighting", wkey)
    score_frames.append(sc)

worder = {k: i for i, k in enumerate(cfg["weights"])}
var = pd.DataFrame(var_rows).sort_values(["year", "weighting", "component"], key=lambda s: s.map(worder)
                                        if s.name == "weighting" else s)
var.to_csv(sm.output.variance, sep="\t", index=False, float_format="%.6g")
loads = pd.DataFrame(load_rows)
loads["vorder"] = loads["variable"].map(order.index)
loads = loads.sort_values(["year", "weighting", "component", "vorder"],
                          key=lambda s: s.map(worder) if s.name == "weighting" else s).drop(columns="vorder")
loads.to_csv(sm.output.loadings, sep="\t", index=False, float_format="%.6g")
scores = pd.concat(score_frames).sort_values(["year", "weighting", "mun"],
                                             key=lambda s: s.map(worder) if s.name == "weighting" else s)
scores.to_csv(sm.output.scores, sep="\t", index=False, float_format="%.5g")
for (y, wkey), g in var.groupby(["year", "weighting"], sort=False):
    print(f"{y} {wkey}: " + "; ".join(f"PC{r.component} {r.variance_pct:.1f}% (phi vs unweighted "
                                      f"{r.congruence_unweighted:+.2f}, closest PC{r.closest_unweighted_component} "
                                      f"{r.congruence_closest:+.2f})" for r in g.itertuples()), file=sys.stderr)
for (y, wkey, k), g in loads[loads["role"] == "active"].groupby(["year", "weighting", "component"], sort=False):
    top = g.reindex(g["loading"].abs().sort_values(ascending=False).index).head(5)
    print(f"{y} {wkey} PC{k}: " + ", ".join(f"{r.label} {r.loading:+.2f}" for r in top.itertuples()),
          file=sys.stderr)
