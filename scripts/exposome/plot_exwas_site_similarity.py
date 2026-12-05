"""Shared exposome architecture between cancer sites: similarity heatmaps (Snakemake script).

Reads results/exwas_site_similarity.tsv and results/exwas_site_clusters.tsv (exwas_site_similarity.py). One panel
per model (negative binomial + state, BYM2): Pearson correlation of the sites' log RR profiles over the exposures,
sites in the BYM2 clustering order ("All cancers" first, it is not clustered), lower triangle, HEATMAP palette with
TwoSlopeNorm centred on 0; text = r, bold = bootstrap 95% interval excludes 0. Lines separate the BYM2 clusters.
"""
import os
import sys

import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "mortality"))
import plot_style as ps  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()
sim = pd.read_csv(sm.input.similarity, sep="\t")
clu = pd.read_csv(sm.input.clusters, sep="\t")
cfg = sm.config["site_similarity"]
years = sm.config["exwas"]["years"]
models = ["Negative binomial + state", "BYM2"]

# <figure name="exwas_site_similarity">
ref = clu[clu["model"] == "BYM2"].sort_values("order")
order = [cfg["total_site"]] + list(ref["site"])
cl = dict(zip(ref["site"], ref["cluster"]))
n = len(order)


def square(model, col):
    d = sim[sim["model"] == model]
    M = pd.DataFrame(np.nan, index=order, columns=order)
    for r in d.itertuples(index=False):
        M.loc[r.site_a, r.site_b] = M.loc[r.site_b, r.site_a] = getattr(r, col)
    return M


mats = {m: square(m, "pearson") for m in models}
vals = np.concatenate([M.to_numpy().ravel() for M in mats.values()])
norm = TwoSlopeNorm(0, min(np.nanmin(vals), -1e-3), np.nanmax(vals))
cmap = LinearSegmentedColormap.from_list("div", ps.HEATMAP)
cmap.set_bad("white")
fig, axes = plt.subplots(1, 2, figsize=(15, 7.4))
for ax, m in zip(axes, models):
    M, lo, hi = mats[m], square(m, "pearson_lo"), square(m, "pearson_hi")
    show = M.to_numpy().copy()
    show[np.triu_indices(n)] = np.nan
    im = ax.imshow(show, cmap=cmap, norm=norm)
    for i in range(n):
        for j in range(i):
            v = M.iat[i, j]
            sig = lo.iat[i, j] > 0 or hi.iat[i, j] < 0
            ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=8,
                    fontweight="bold" if sig else "normal",
                    color="white" if abs(norm(v) - 0.5) > 0.33 else ps.TEXT)
    # cluster boundaries (BYM2 clusters, sites after "All cancers")
    for i in range(2, n):
        if cl[order[i]] != cl[order[i - 1]]:
            ax.plot([-0.5, i - 0.5], [i - 0.5, i - 0.5], color=ps.TEXT, linewidth=1.2)
            ax.plot([i - 0.5, i - 0.5], [i - 0.5, n - 0.5], color=ps.TEXT, linewidth=1.2)
    ax.set_xticks(range(n), order, rotation=45, ha="right", rotation_mode="anchor", fontsize=9)
    ax.set_yticks(range(n), order if ax is axes[0] else [""] * n, fontsize=9)
    ax.tick_params(length=0)
    ax.grid(False)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_title(m, fontsize=11)
cb = fig.colorbar(im, cax=fig.add_axes([0.93, 0.35, 0.012, 0.45]))
cb.set_label("Correlation of log RR profiles", color=ps.TEXT2)
cb.outline.set_visible(False)
fig.suptitle(f"Do cancer sites share their exposome associations? Brazilian municipalities, {years[0]}–{years[1]}",
             x=0.02, ha="left", fontsize=14, fontweight="bold", color=ps.TEXT)
fig.text(0.02, 0.925, "Pearson correlation between two sites of their rate ratios per 1 SD over the 27 exposures "
         "(ExWAS, log scale) · bold = bootstrap 95% interval excludes 0\nlines = clusters of the BYM2 profiles "
         f"(average linkage on 1 − r, k = {cfg['k']}; All cancers not clustered)", fontsize=9.5, color=ps.TEXT2,
         va="top")
fig.subplots_adjust(left=0.1, right=0.91, top=0.86, bottom=0.2, wspace=0.05)
fig.savefig(sm.output[0], dpi=ps.DPI)
plt.close(fig)
# </figure>
