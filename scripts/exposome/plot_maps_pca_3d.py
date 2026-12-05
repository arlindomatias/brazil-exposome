"""3D scatter of the municipal scores on the first three principal components, one figure per census year
(Snakemake script; tables from scripts/exposome/maps_pca.py).

plots/maps_pca_scores_3d_<year>.png: one panel per weighting (config `maps.pca.weights`), one point per municipality
at its standardised scores (weighted SD units) on PC1, PC2, PC3, coloured by region (plot_style.REGION_COLOURS, the
project's regional palette). Each axis names its share of variance and the variables with the largest positive and
negative loadings, because a component number does not describe the same variables in every panel. Signs oriented as
in maps_pca.py (like the unweighted reference PCA). Same viewing angle in every panel (config
`maps.pca.view_3d`: elevation, azimuth); points drawn in random order so no region hides the others systematically.
"""
import os
import sys
import textwrap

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
elev, azim = cfg.get("view_3d", [22, -55])
years = [int(y) for y in sm.params.years]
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
    return (f"PC{k} ({r.variance_pct:.1f}%)\n" + textwrap.fill(f"+ {g['label'].iloc[-1]}", 26) + "\n"
            + textwrap.fill(f"− {g['label'].iloc[0]}", 26))


# <figure name="maps_pca_scores_3d">
for year, out in zip(years, sm.output):
    nw = len(wlabels)
    fig = plt.figure(figsize=(7.2 * nw, 7.6))
    for j, w in enumerate(wlabels):
        ax = fig.add_axes([0.965 * j / nw, 0.08, 0.965 / nw, 0.76], projection="3d")   # right margin: z label
        s = scores[(scores["year"] == year) & (scores["weighting"] == w)]
        s = s.iloc[rng.permutation(len(s))]
        ax.scatter(s["pc1"], s["pc2"], s["pc3"], c=s["region"].map(ps.REGION_COLOURS), s=4, alpha=0.6,
                   linewidths=0, depthshade=False)
        for k, setter in zip((1, 2, 3), (ax.set_xlabel, ax.set_ylabel, ax.set_zlabel)):
            setter(axis_label(year, w, k), fontsize=8, color=ps.TEXT2, labelpad=16)
        ax.tick_params(labelsize=7, colors=ps.TEXT2, pad=1)
        ax.view_init(elev=elev, azim=azim)
        for a in (ax.xaxis, ax.yaxis, ax.zaxis):
            a.pane.set_facecolor((1, 1, 1, 0))
            a.pane.set_edgecolor(ps.GRID)
            a._axinfo["grid"]["color"] = ps.GRID
            a._axinfo["grid"]["linewidth"] = 0.5
        ax.set_box_aspect(None, zoom=0.98)
        kish = var[(var["year"] == year) & (var["weighting"] == w)]["kish_n_eff"].iloc[0]
        fig.text(0.965 * (j + 0.5) / nw, 0.83, f"{wlabels[w]}\n(Kish n_eff {kish:,.0f})", ha="center", va="top",
                 fontsize=11.5, fontweight="bold", color=ps.TEXT, linespacing=1.3)
        print(f"{year} {w}: {len(s)} municipalities; region means PC1 "
              + ", ".join(f"{r} {v:+.2f}" for r, v in s.groupby("region")["pc1"].mean().items()), file=sys.stderr)
    handles = [Line2D([], [], marker="o", ls="", color=c, markersize=7, label=r) for r, c in ps.REGION_COLOURS.items()]
    fig.legend(handles=handles, loc="lower center", ncol=len(handles), frameon=False, fontsize=10,
               labelcolor=ps.TEXT, bbox_to_anchor=(0.5, 0.01))
    fig.text(0.015, 0.98, f"Municipal scores on the first three principal components, {year}", fontsize=15,
             fontweight="bold", color=ps.TEXT, va="top")
    fig.text(0.015, 0.935, textwrap.fill(
        "One point per municipality (scores in weighted SD units; 0 = weighted mean of the version), coloured by "
        "region. One PCA of the mapped variables per weighting: each axis names its share of variance and the "
        "variables with the largest positive (+) and negative (−) loadings, since a component number can describe "
        f"different variables in each panel. Signs oriented like the unweighted {cfg['reference']['year']} PCA.",
        200), fontsize=9, color=ps.TEXT2, va="top", linespacing=1.4)
    fig.savefig(out, dpi=ps.DPI)
    plt.close(fig)
# </figure>
