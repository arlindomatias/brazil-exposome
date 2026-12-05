"""Scatter plots of the municipal scores on the first three principal components, in pairs, one figure per census
year (Snakemake script; tables from scripts/exposome/maps_pca.py).

plots/maps_pca_scores_2d_<year>.png: rows = weightings (config `maps.pca.weights`), columns = component pairs PC1 x PC2,
PC1 x PC3, PC2 x PC3; one point per municipality at its standardised scores (weighted SD units; 0 = weighted mean of
the version, grey reference lines), coloured by region (plot_style.REGION_COLOURS), points drawn in random order so
no region hides the others systematically. Each axis names its share of variance and the variables with the largest
positive and negative loadings, because a component number does not describe the same variables in every row. Axis
limits are shared within a row (same component, same version). Signs oriented as in maps_pca.py.
"""
import os
import sys
import textwrap
from itertools import combinations

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "mortality"))
import plot_style as ps  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

ps.apply()
cfg = sm.config["maps"]["pca"]
wlabels = cfg["weights"]
years = [int(y) for y in sm.params.years]
K = int(cfg["components"])
pairs = list(combinations(range(1, min(K, 3) + 1), 2))
var = pd.read_csv(sm.input.variance, sep="\t")
loads = pd.read_csv(sm.input.loadings, sep="\t")
scores = pd.read_csv(sm.input.scores, sep="\t", dtype={"mun": str})
regions = pd.read_csv(sm.input.regions, sep="\t", dtype={"uf": str}).set_index("uf")["region"]
scores["region"] = scores["mun"].str[:2].map(regions)
if scores["region"].isna().any():
    raise ValueError(f"municipalities without region: {scores.loc[scores['region'].isna(), 'mun'].unique()[:5]}")
rng = np.random.default_rng(1)


def axis_label(y, w, k):
    r = var[(var["year"] == y) & (var["weighting"] == w) & (var["component"] == k)].iloc[0]
    g = loads[(loads["year"] == y) & (loads["weighting"] == w) & (loads["component"] == k)
              & (loads["role"] == "active")].sort_values("loading")
    return f"PC{k} ({r.variance_pct:.1f}%): + {g['label'].iloc[-1]} / − {g['label'].iloc[0]}"


# <figure name="maps_pca_scores_2d">
for year, out in zip(years, sm.output):
    nr, nc = len(wlabels), len(pairs)
    fig, axes = plt.subplots(nr, nc, figsize=(5.6 * nc + 0.9, 5.3 * nr + 1.5), squeeze=False)
    for i, w in enumerate(wlabels):
        s = scores[(scores["year"] == year) & (scores["weighting"] == w)]
        s = s.iloc[rng.permutation(len(s))]
        colours = s["region"].map(ps.REGION_COLOURS)
        lim = {k: (s[f"pc{k}"].min() - 0.2, s[f"pc{k}"].max() + 0.2) for k in range(1, 4)}
        for j, (a, b) in enumerate(pairs):
            ax = axes[i, j]
            ax.axhline(0, color=ps.REFERENCE, lw=0.6, zorder=0)
            ax.axvline(0, color=ps.REFERENCE, lw=0.6, zorder=0)
            ax.scatter(s[f"pc{a}"], s[f"pc{b}"], c=colours, s=4, alpha=0.55, linewidths=0, rasterized=True)
            ax.set_xlim(lim[a])
            ax.set_ylim(lim[b])
            ax.set_xlabel(textwrap.fill(axis_label(year, w, a), 48), fontsize=8.5, color=ps.TEXT2)
            ax.set_ylabel(textwrap.fill(axis_label(year, w, b), 48), fontsize=8.5, color=ps.TEXT2)
            ax.tick_params(labelsize=8, colors=ps.TEXT2)
            ax.grid(False)
            if j == 0:
                kish = var[(var["year"] == year) & (var["weighting"] == w)]["kish_n_eff"].iloc[0]
                ax.text(-0.3, 0.5, f"{wlabels[w]}\n(Kish n_eff {kish:,.0f})", transform=ax.transAxes,
                        rotation=90, ha="right", va="center", fontsize=11.5, fontweight="bold", color=ps.TEXT,
                        linespacing=1.3)
            if i == 0:
                ax.set_title(f"PC{a} × PC{b}", fontsize=12, fontweight="bold", color=ps.TEXT, loc="left", pad=10)
        means = s.groupby("region")[["pc1", "pc2", "pc3"]].mean()
        print(f"{year} {w}: region means\n{means.round(2).to_string()}", file=sys.stderr)
    handles = [Line2D([], [], marker="o", ls="", color=c, markersize=7, label=r) for r, c in ps.REGION_COLOURS.items()]
    fig.legend(handles=handles, loc="lower center", ncol=len(handles), frameon=False, fontsize=10.5,
               labelcolor=ps.TEXT, bbox_to_anchor=(0.5, 0.0))
    W, H = fig.get_size_inches()
    fig.suptitle(f"Municipal scores on the first three principal components, {year}", x=0.015, y=1 - 0.2 / H,
                 ha="left", fontsize=15, fontweight="bold", color=ps.TEXT)
    fig.text(0.015, 1 - 0.55 / H, textwrap.fill(
        "One point per municipality (scores in weighted SD units; 0 = weighted mean of the version), coloured by "
        "region. One PCA of the mapped variables per weighting (rows): each axis names its share of variance and the "
        "variables with the largest positive (+) and negative (−) loadings, since a component number can describe "
        f"different variables in each row. Signs oriented like the unweighted {cfg['reference']['year']} PCA.",
        int(W * 15)), fontsize=9, color=ps.TEXT2, va="top", linespacing=1.4)
    fig.subplots_adjust(left=0.1, right=0.985, bottom=0.08, top=1 - 1.25 / H, wspace=0.32, hspace=0.42)
    fig.savefig(out, dpi=ps.DPI)
    plt.close(fig)
# </figure>
