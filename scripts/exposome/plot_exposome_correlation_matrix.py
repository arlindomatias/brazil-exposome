"""Correlation-matrix heatmaps of the municipal exposome, one figure per census year (Snakemake script).

Input: results/exposome_correlation_matrix.tsv (Spearman, lower triangle) and results/exposome_dictionary.tsv
(domains). Variables in the table order (grouped by domain), lines between domains, domain names with a bracket on the
left; rows "number. variable", columns only the number. Colours: the heatmap palette of plot_style (blue = most
negative, white = 0, red = most positive; each arm scaled to its own extreme over all census years, so the figures
share one scale); empty pairs in grey. With ~90 variables the values are not printed (they are in the table).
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
cor = pd.read_csv(sm.input.table, sep="\t")
dic = pd.read_csv(sm.input.dictionary, sep="\t").set_index("variable")

# <figure name="exposome_correlation">
cmap = LinearSegmentedColormap.from_list("div", ps.HEATMAP)
cmap.set_bad(ps.HEATMAP_NA)
norm = TwoSlopeNorm(0, cor["rho"].min(), cor["rho"].max())
for y, out in zip(sm.params.years, sm.output):
    c = cor[cor["year"] == int(y)]
    order = list(dict.fromkeys([c["var2"].iloc[0]] + c["var1"].tolist()))
    n = len(order)
    pos = {v: k for k, v in enumerate(order)}
    M = np.full((n, n), np.nan)
    for v1, v2, r in c[["var1", "var2", "rho"]].itertuples(index=False):
        M[pos[v1], pos[v2]] = r
    upper = np.triu(np.ones((n, n), bool))
    Mm = np.ma.masked_where(upper, M)
    dom = dic.loc[order, "domain"].tolist()
    starts = [i for i in range(n) if i == 0 or dom[i] != dom[i - 1]]
    fig, ax = plt.subplots(figsize=(15, 12.6))
    im = ax.imshow(np.ma.filled(Mm, np.nan), cmap=cmap, norm=norm, interpolation="nearest")
    ax.imshow(np.where(upper, 1.0, np.nan), cmap=LinearSegmentedColormap.from_list("w", ["white", "white"]),
              interpolation="nearest")                                  # upper triangle and diagonal blank
    ax.set_xticks(range(n), [str(i + 1) for i in range(n)], fontsize=5, rotation=90)
    ax.set_yticks(range(n), [f"{i + 1}. {v}" for i, v in enumerate(order)], fontsize=5.5)
    ax.tick_params(length=0, pad=1)
    ax.grid(False)
    for s in ax.spines.values():
        s.set_visible(False)
    for st in starts[1:]:   # domain separators, only inside the lower triangle
        ax.plot([-0.5, st - 0.5], [st - 0.5, st - 0.5], color=ps.TEXT2, linewidth=0.6)
        ax.plot([st - 0.5, st - 0.5], [st - 0.5, n - 0.5], color=ps.TEXT2, linewidth=0.6)
    cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.01, shrink=0.5)
    cb.set_label("Spearman correlation", color=ps.TEXT2)
    cb.outline.set_visible(False)
    n_mun = int(c["n"].median())
    fig.suptitle(f"Municipal exposome: correlation between variables, census year {y}", x=0.02, ha="left",
                 fontsize=15, fontweight="bold", color=ps.TEXT)
    fig.text(0.02, 0.955, f"Spearman correlation across municipalities ({n} variables; median {n_mun:,} municipalities "
             f"per pair, pairwise complete) · blue negative, red positive, grey not computed · no test: municipalities "
             f"are spatially autocorrelated", fontsize=9.5, color=ps.TEXT2, va="top")
    ax.set_anchor("NW")
    fig.subplots_adjust(left=0.2, right=0.93, top=0.925, bottom=0.03)   # fixed margins: room for row and domain names
    # domain names left of the row labels, with a bracket spanning the domain's rows
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    x_lab = min(tl.get_window_extent(rend).x0 for tl in ax.get_yticklabels()) / fig.bbox.width
    for k, st in enumerate(starts):
        end = starts[k + 1] if k + 1 < len(starts) else n
        y_top, y_bot = (ax.transData.transform((0, v))[1] / fig.bbox.height for v in (st - 0.4, end - 0.6))
        xb = x_lab - 0.006
        fig.add_artist(plt.Line2D([xb, xb], [y_bot, y_top], color=ps.TEXT2, linewidth=0.8, transform=fig.transFigure))
        name = dom[st].replace(" ", "\n", 1) if len(dom[st]) > 13 and end - st > 2 else dom[st]
        fig.text(xb - 0.004, (y_top + y_bot) / 2, name, ha="right", va="center",
                 fontsize=8 if end - st > 1 else 6.5, color=ps.TEXT, fontweight="bold")
    fig.savefig(out, dpi=ps.DPI)
    plt.close(fig)
    print(f"{y}: {n} variables, {len(starts)} domains -> {out}", file=sys.stderr)
# </figure>
