"""Correlation between the municipal exposome variables, national and within states (Snakemake script).

Municipalities with every variable (complete cases of results/exposome_matrix.tsv). Two correlations per pair:
- national: Spearman correlation (Pearson correlation of the ranks);
- within_state: each variable's ranks minus the mean rank of its state (UF), then Pearson correlation of these
  residuals. Contrasts between states (region, climate zone, registration) are removed, as in the ExWAS with state
  fixed effects.

Significance with Dutilleul's modified t test (Dutilleul 1993; Clifford, Richardson & Hemon 1989), which replaces
the number of municipalities by an effective sample size that accounts for spatial autocorrelation:
    n_eff = 1 + n^2 / (n + sum_k n_k I_x,k I_y,k),
where k are distance classes (config `exposome.correlation.distance_classes`, equal numbers of pairs; great-circle
distance between municipality centroids), n_k the number of ordered pairs in class k and I_x,k Moran's
autocorrelation of variable x in class k (the variable as correlated: ranks or within-state residual ranks).
t = r sqrt((n_eff - 2) / (1 - r^2)), two-sided, n_eff - 2 df; Benjamini-Hochberg q over the pairs of each scope.
marked = q < `exposome.alpha` and |r| > `exposome.mark_min_abs_r` (the asterisk in the figures).

Outputs: results/exposome_correlation.tsv (national) and results/exposome_correlation_within_state.tsv (square
matrices), results/exposome_correlation_tests.tsv (scope, var1, var2, rho, n, n_eff, p, q_bh, significant, marked).
"""
import sys

import numpy as np
import pandas as pd
from scipy.stats import t as tdist
from statsmodels.stats.multitest import multipletests

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config["exposome"]
alpha, min_r = float(cfg["alpha"]), float(cfg["mark_min_abs_r"])
n_classes = int(cfg["correlation"]["distance_classes"])

var = pd.read_csv(sm.input.variables, sep="\t")
order = var["variable"].tolist()
m = pd.read_csv(sm.input.matrix, sep="\t", dtype={"mun": str, "uf": str}).dropna(subset=order)
coords = pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str}).set_index("mun").loc[m["mun"]]
n = len(m)

R = m[order].rank()
scopes = {"national": R, "within_state": R - R.groupby(m["uf"].values).transform("mean")}

# all unordered pairs of municipalities, great-circle distance, equal-frequency distance classes
lat, lon = np.radians(coords["lat"].to_numpy()), np.radians(coords["lon"].to_numpy())
ii, jj = np.triu_indices(n, 1)
ii, jj = ii.astype(np.int32), jj.astype(np.int32)
dist = np.empty(len(ii), dtype=np.float32)
step = 2_000_000
for a in range(0, len(ii), step):
    i, j = ii[a:a + step], jj[a:a + step]
    h = (np.sin((lat[j] - lat[i]) / 2) ** 2 + np.cos(lat[i]) * np.cos(lat[j]) * np.sin((lon[j] - lon[i]) / 2) ** 2)
    dist[a:a + step] = 2 * 6371.0 * np.arcsin(np.sqrt(h))
edges = np.quantile(dist, np.linspace(0, 1, n_classes + 1))
cls = np.clip(np.searchsorted(edges, dist, side="right") - 1, 0, n_classes - 1).astype(np.int16)
del dist
n_k = 2 * np.bincount(cls, minlength=n_classes).astype(float)          # ordered pairs per class
print(f"{n} municipalities, {len(ii):,} pairs; distance classes (km): {np.round(edges).astype(int).tolist()}",
      file=sys.stderr)


def correlogram(z):
    """Moran's I of z in each distance class."""
    z = (z - z.mean()) / z.std(ddof=0)
    s = np.bincount(cls, weights=z[ii] * z[jj], minlength=n_classes)
    return 2 * s / n_k            # (sum over ordered pairs of z_i z_j) / n_k, with sum z^2 / n = 1


tests, mats = [], {}
for scope, D in scopes.items():
    C = D.corr()                  # Pearson of (residual) ranks
    mats[scope] = C
    I = {v: correlogram(D[v].to_numpy()) for v in order}
    for a_, va in enumerate(order):
        for vb in order[a_ + 1:]:
            r = C.loc[va, vb]
            n_eff = 1 + n ** 2 / (n + np.sum(n_k * I[va] * I[vb]))
            n_eff = min(max(n_eff, 3.0), n)
            t = r * np.sqrt((n_eff - 2) / (1 - r ** 2))
            tests.append(dict(scope=scope, var1=va, var2=vb, rho=r, n=n, n_eff=n_eff,
                              p=2 * tdist.sf(abs(t), n_eff - 2)))
    print(f"{scope}: lag-1 Moran's I of the variables {min(I[v][0] for v in order):.2f}–"
          f"{max(I[v][0] for v in order):.2f}", file=sys.stderr)

tests = pd.DataFrame(tests)
tests["q_bh"] = np.nan
for scope, g in tests.groupby("scope"):
    tests.loc[g.index, "q_bh"] = multipletests(g["p"], method="fdr_bh")[1]
tests["significant"] = tests["q_bh"] < alpha
tests["marked"] = tests["significant"] & (tests["rho"].abs() > min_r)
tests.to_csv(sm.output.tests, sep="\t", index=False, float_format="%.4g")
for scope, out in [("national", sm.output.national), ("within_state", sm.output.within_state)]:
    mats[scope].rename_axis("variable").reset_index().to_csv(out, sep="\t", index=False, float_format="%.4f")
for scope, g in tests.groupby("scope", sort=False):
    print(f"{scope}: median n_eff {g['n_eff'].median():.0f} (range {g['n_eff'].min():.0f}–{g['n_eff'].max():.0f}); "
          f"q < {alpha}: {int(g['significant'].sum())}/{len(g)}; |r| > {min_r}: {int((g['rho'].abs() > min_r).sum())}; "
          f"marked: {int(g['marked'].sum())}", file=sys.stderr)
