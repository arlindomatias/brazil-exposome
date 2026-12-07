"""Spearman correlation between the variables drawn on the municipal maps per period, with effect sizes and tests
(Snakemake script). User decision 2026-12-05: analyses use only the mapped variables (scripts/exposome/map_variables.py),
not the whole exposome.

Input: results/exposome_long.tsv (mun, year, variable, value), results/exposome_dictionary.tsv (variable order,
domain) and data/municipality_coordinates.tsv (centroids). Periods (params.periods = config
`maps.correlation.periods`, user decision 2026-12-07): the initial and the final period of the outcome analyses instead
of one matrix per census year; label -> census years, municipal value = mean of the years present. For each period:
the mapped variables with values in it (time-invariant ones included in every period), in dictionary order grouped by domain (domains in order of
first appearance); Spearman correlation across municipalities with pairwise-complete observations (at least config
`exposome.correlation_min_n` municipalities, otherwise empty).

Effect size: rho itself, r^2 and Cohen's class of |rho| (< 0.1 negligible, 0.1-0.3 small, 0.3-0.5 moderate,
>= 0.5 large). Two tests, each with Benjamini-Hochberg q values over the pairs of the year:
- naive: t = rho sqrt((n - 2) / (1 - rho^2)), n - 2 df. Assumes independent municipalities; neighbouring
  municipalities are alike, so these p values are far too small (kept for reference);
- spatial (main): Dutilleul's modified t test (Dutilleul 1993; Clifford, Richardson & Hemon 1989): n replaced by the
  effective sample size n_eff = 1 + n^2 / (n + sum_k n_k I_x,k I_y,k), with I_x,k Moran's autocorrelation of the ranks
  of x in distance class k (config `exposome.correlation_distance_classes` classes with equal numbers of municipality
  pairs, great-circle distance between centroids), n_k the ordered pairs in class k; n_eff bounded to [3, n]. Each
  variable's correlogram uses its own non-missing municipalities (standardised ranks, missing set to 0), an
  approximation when the two variables cover different municipalities (few variables miss more than 0.1%).
95% confidence interval of rho: Fisher z with the Bonett-Wright standard error for Spearman,
sqrt((1 + rho^2 / 2) / (n_eff - 3)), using n_eff (so it matches the spatial test).

Output results/maps_correlation_matrix.tsv: year (= period label), var1, var2 (lower triangle, var1 after var2 in the order),
domain1, domain2, rho, ci_low, ci_high, r2, effect_size, n, p_naive, q_naive, n_eff, p_spatial, q_spatial.
"""
import sys

import numpy as np
import pandas as pd
from scipy.stats import t as tdist
from statsmodels.stats.multitest import multipletests

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.scriptdir)
from map_variables import map_variables  # noqa: E402

cfg = sm.config["exposome"]
dic = pd.read_csv(sm.input.dictionary, sep="\t")
dom_order = list(dict.fromkeys(dic["domain"]))
dic["dom_rank"] = dic["domain"].map({d: k for k, d in enumerate(dom_order)})
mapped = set(map_variables(sm.config)[0])
order = [v for v in dic.sort_values("dom_rank", kind="stable")["variable"] if v in mapped]
if mapped - set(order):
    raise ValueError(f"mapped variables missing from the dictionary: {sorted(mapped - set(order))}")
domain = dic.set_index("variable")["domain"]
long = pd.read_csv(sm.input.long, sep="\t", dtype={"mun": str})
coords = pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str}).set_index("mun").sort_index()
min_n = int(cfg["correlation_min_n"])
n_classes = int(cfg["correlation_distance_classes"])

# all unordered pairs of municipalities, great-circle distance, equal-frequency distance classes
muns = coords.index
N = len(muns)
lat, lon = np.radians(coords["lat"].to_numpy()), np.radians(coords["lon"].to_numpy())
ii, jj = np.triu_indices(N, 1)
ii, jj = ii.astype(np.int32), jj.astype(np.int32)
dist = np.empty(len(ii), dtype=np.float32)
step = 2_000_000
for a in range(0, len(ii), step):
    i, j = ii[a:a + step], jj[a:a + step]
    h = np.sin((lat[j] - lat[i]) / 2) ** 2 + np.cos(lat[i]) * np.cos(lat[j]) * np.sin((lon[j] - lon[i]) / 2) ** 2
    dist[a:a + step] = 2 * 6371.0 * np.arcsin(np.sqrt(h))
edges = np.quantile(dist, np.linspace(0, 1, n_classes + 1))
cls = np.clip(np.searchsorted(edges, dist, side="right") - 1, 0, n_classes - 1).astype(np.int16)
del dist
n_k = 2 * np.bincount(cls, minlength=n_classes).astype(float)          # ordered pairs per class
print(f"{N} municipalities, {len(ii):,} pairs; distance classes (km): {np.round(edges).astype(int).tolist()}",
      file=sys.stderr)


def correlogram(x):
    """Moran's I of the ranks of x (missing -> 0 after standardising) in each distance class."""
    z = x.rank().to_numpy()
    ok = np.isfinite(z)
    z = np.where(ok, (z - np.nanmean(z)) / np.nanstd(z), 0.0)
    s = np.bincount(cls, weights=z[ii] * z[jj], minlength=n_classes)
    return 2 * s / n_k


def effect(r):
    a = abs(r)
    return "negligible" if a < 0.1 else "small" if a < 0.3 else "moderate" if a < 0.5 else "large"


rows = []
# One matrix per period of config maps.correlation.periods (user decision 2026-12-07): label -> census years; the
# value of a municipality is the mean of the years present (one year = that year), as in scripts/exposome/census_mean.py.
for y, census in sm.params.periods.items():
    census = [int(v) for v in census]
    w = (long[long["year"].isin(census)].dropna(subset=["value"]).groupby(["mun", "variable"])["value"].mean()
         .unstack("variable").reindex(muns))
    vs = [v for v in order if v in w.columns and w[v].nunique() > 1]
    w = w[vs]
    r = w.corr(method="spearman", min_periods=min_n)           # pairwise complete, ranked per pair
    ok = w.notna().astype(int)
    n = ok.T @ ok
    I = {v: correlogram(w[v]) for v in vs}
    for a_ in range(len(vs)):
        for b_ in range(a_):
            va, vb, rho, nn = vs[a_], vs[b_], r.iloc[a_, b_], int(n.iloc[a_, b_])
            n_eff = 1 + nn ** 2 / (nn + np.sum(n_k * I[va] * I[vb]))
            n_eff = min(max(n_eff, 3.0), nn)
            rows.append(dict(year=y, var1=va, var2=vb, domain1=domain[va], domain2=domain[vb], rho=rho, n=nn,
                             n_eff=n_eff))
    print(f"{y}: {len(vs)} variables; lag-1 Moran's I of the ranks {min(I[v][0] for v in vs):.2f}-"
          f"{max(I[v][0] for v in vs):.2f}", file=sys.stderr)
out = pd.DataFrame(rows)
rho = out["rho"].clip(-0.999999, 0.999999)
for kind, nn in [("naive", out["n"]), ("spatial", out["n_eff"])]:
    t = rho * np.sqrt((nn - 2) / (1 - rho ** 2))
    out[f"p_{kind}"] = 2 * tdist.sf(np.abs(t), nn - 2)
    out[f"q_{kind}"] = np.nan
    for y, g in out.groupby("year"):
        ok = g[f"p_{kind}"].notna()
        out.loc[g.index[ok], f"q_{kind}"] = multipletests(g.loc[ok, f"p_{kind}"], method="fdr_bh")[1]
se = np.sqrt((1 + rho ** 2 / 2) / (out["n_eff"] - 3).clip(lower=1e-9))
z = np.arctanh(rho)
out["ci_low"], out["ci_high"] = np.tanh(z - 1.96 * se), np.tanh(z + 1.96 * se)
out.loc[out["n_eff"] <= 3, ["ci_low", "ci_high"]] = np.nan
out["r2"] = out["rho"] ** 2
out["effect_size"] = out["rho"].map(effect)
out = out[["year", "var1", "var2", "domain1", "domain2", "rho", "ci_low", "ci_high", "r2", "effect_size", "n",
           "p_naive", "q_naive", "n_eff", "p_spatial", "q_spatial"]]
out.to_csv(sm.output[0], sep="\t", index=False, float_format="%.4g")
alpha = float(cfg["alpha"])
for y, g in out.groupby("year"):
    print(f"{y}: {len(g)} pairs; median n_eff {g['n_eff'].median():.0f} (range {g['n_eff'].min():.0f}-"
          f"{g['n_eff'].max():.0f}); q < {alpha}: naive {int((g['q_naive'] < alpha).sum())}, spatial "
          f"{int((g['q_spatial'] < alpha).sum())}; spatial q < {alpha} and large effect "
          f"{int(((g['q_spatial'] < alpha) & (g['effect_size'] == 'large')).sum())}; effect sizes "
          f"{g['effect_size'].value_counts().to_dict()}", file=sys.stderr)
