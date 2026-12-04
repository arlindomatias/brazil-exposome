"""Correlation heatmaps of the municipal exposome, national and within states (Snakemake script).

One figure per scope: national Spearman correlation (results/exposome_correlation.tsv) and within-state
correlation (ranks minus the state mean rank, results/exposome_correlation_within_state.tsv). Variables grouped by
domain (results/exposome_variables.tsv, in config order), lines between domains, domain names on the left. Rows
are labelled "number. name"; columns only by the number. Colours: the heatmap palette of plot_style (blue = most
negative, white = 0, red = most positive; each arm scaled to its own extreme over both figures, so they share one
scale). Lower triangle with the values; the diagonal is left empty. An asterisk marks the pairs with |r| above
config `exposome.mark_min_abs_r` and a Benjamini-Hochberg q value (Dutilleul's test, effective sample size) below
`exposome.alpha` (column `marked` of results/exposome_correlation_tests.tsv).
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
var = pd.read_csv(sm.input.variables, sep="\t")
tests = pd.read_csv(sm.input.tests, sep="\t")
corrs = {"national": pd.read_csv(sm.input.national, sep="\t").set_index("variable"),
         "within_state": pd.read_csv(sm.input.within_state, sep="\t").set_index("variable")}

# <figure name="exposome_correlation">
order = var["variable"].tolist()
n = len(order)
min_r = float(sm.config["exposome"]["mark_min_abs_r"])
alpha = sm.config["exposome"]["alpha"]
low = np.tril(np.ones((n, n), bool), -1)
Ms = {k: np.where(low, c.loc[order, order].to_numpy(), np.nan) for k, c in corrs.items()}
cmap = LinearSegmentedColormap.from_list("div", ps.HEATMAP)
cmap.set_bad("white")
norm = TwoSlopeNorm(0, min(np.nanmin(M) for M in Ms.values()), max(np.nanmax(M) for M in Ms.values()))
year = int(var["year"].iloc[0])
n_mun = int(tests["n"].iloc[0])
TITLES = {"national": ("Municipal exposome: correlation between exposures, Brazil",
                       "Spearman correlation across municipalities"),
          "within_state": ("Municipal exposome: correlation within states, Brazil",
                           "Spearman correlation after removing each state's mean rank (contrasts between states "
                           "removed)")}
dom = var["domain"].tolist()
starts = [i for i in range(n) if i == 0 or dom[i] != dom[i - 1]]
labels = [f"{i + 1}. {lab}" for i, lab in enumerate(var["label"])]
for scope, out in [("national", sm.output.national), ("within_state", sm.output.within_state)]:
    M, C = Ms[scope], corrs[scope].loc[order, order].to_numpy()
    t = tests[tests["scope"] == scope]
    marked = {frozenset(k) for k in t.loc[t["marked"], ["var1", "var2"]].itertuples(index=False)}
    fig, ax = plt.subplots(figsize=(13, 9.8))
    im = ax.imshow(M, cmap=cmap, norm=norm)
    for i in range(n):
        for j in range(i):
            star = "*" if frozenset((order[i], order[j])) in marked else ""
            ax.text(j, i, f"{C[i, j]:.2f}".replace("0.", ".").replace("-.", "−.") + star, ha="center", va="center",
                    fontsize=6.5, color="white" if abs(norm(C[i, j]) - 0.5) > 0.33 else ps.TEXT)
    ax.set_xticks(range(n), [str(i + 1) for i in range(n)], fontsize=8.5)
    ax.set_yticks(range(n), labels, fontsize=8.5)
    ax.tick_params(length=0)
    ax.grid(False)
    for s in ax.spines.values():
        s.set_visible(False)
    for st in starts[1:]:   # domain separators, only inside the lower triangle
        ax.plot([-0.5, st - 0.5], [st - 0.5, st - 0.5], color=ps.TEXT2, linewidth=0.8)
        ax.plot([st - 0.5, st - 0.5], [st - 0.5, n - 0.5], color=ps.TEXT2, linewidth=0.8)
    cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02, shrink=0.6)
    cb.set_label("Spearman correlation", color=ps.TEXT2)
    cb.outline.set_visible(False)
    title, sub = TITLES[scope]
    fig.suptitle(f"{title} ({n} variables, census {year} and recent data)", x=0.02, ha="left", fontsize=14,
                 fontweight="bold", color=ps.TEXT)
    fig.text(0.02, 0.945, f"{sub} · {n_mun:,} municipalities\nblue negative, red positive · * |r| > {min_r} and "
             f"Benjamini–Hochberg q < {alpha} (Dutilleul's test: effective sample size for spatial autocorrelation)",
             fontsize=9.5, color=ps.TEXT2, va="top")
    ax.set_anchor("W")
    fig.subplots_adjust(left=0.32, right=0.9, top=0.9, bottom=0.05)   # fixed margins: room for row and domain names
    # domain names left of the row labels, with a bracket spanning the domain's rows
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    x_lab = min(tl.get_window_extent(rend).x0 for tl in ax.get_yticklabels()) / fig.bbox.width
    for k, st in enumerate(starts):
        end = starts[k + 1] if k + 1 < len(starts) else n
        y_top, y_bot = (ax.transData.transform((0, y))[1] / fig.bbox.height for y in (st - 0.4, end - 0.6))
        xb = x_lab - 0.008
        fig.add_artist(plt.Line2D([xb, xb], [y_bot, y_top], color=ps.TEXT2, linewidth=1, transform=fig.transFigure))
        name = dom[st].replace(" and ", "\nand ") if len(dom[st]) > 14 else dom[st]   # long names on 2 lines
        fig.text(xb - 0.006, (y_top + y_bot) / 2, name, ha="right", va="center", fontsize=10, color=ps.TEXT,
                 fontweight="bold")
    fig.savefig(out, dpi=ps.DPI)
    plt.close(fig)
# </figure>
