"""Seasonal effect of cancer deaths per day by immediate cause of death (Snakemake script): small
multiples, one panel per group, same y axis; the all-cancer curve in grey in every panel as reference.
Reads results/immediate_cause_seasonal.tsv and results/immediate_cause_summary.tsv.
"""
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.scriptdir)
import plot_style as ps  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()

# <figure name="immediate_cause_seasonal">
# One panel per immediate-cause group (fixed palette order = config order); grey = all cancer deaths
seas = pd.read_csv(sm.input.seasonal, sep="\t")
summ = pd.read_csv(sm.input.summary, sep="\t").set_index("group")
groups = [g for g in summ.index if g != "All cancer deaths"]
ref = seas[seas["group"] == "All cancer deaths"]
ncol = 4
nrow = int(np.ceil(len(groups) / ncol))
fig, axes = plt.subplots(nrow, ncol, figsize=(13, 3.6 * nrow), sharex=True, sharey=True)
for ax, g, colour in zip(axes.flat, groups, ps.PALETTE):
    s = seas[seas["group"] == g]
    ax.axhline(0, color=ps.REFERENCE, linewidth=0.8)
    ax.fill_between(s["month"], s["seasonal_pct_min"], s["seasonal_pct_max"], color=colour, alpha=0.15, linewidth=0)
    ax.plot(ref["month"], ref["seasonal_pct_mean"], color=ps.TEXT2, linewidth=1.4, linestyle=(0, (3, 2)))
    ax.plot(s["month"], s["seasonal_pct_mean"], color=colour, linewidth=2.2, marker="o", markersize=3.5)
    ax.set_title(g, loc="left", fontsize=10, fontweight="bold", color=ps.TEXT)
    ax.text(0.02, 0.97, f"{summ.loc[g, 'share_pct']:.1f}% of deaths", transform=ax.transAxes, va="top",
            fontsize=8.5, color=ps.TEXT2)
    ax.set_xticks(range(1, 13), [m[0] for m in ps.MONTHS], fontsize=8.5)
    ax.tick_params(length=0, labelsize=8.5)
for ax in axes.flat[len(groups):]:
    ax.axis("off")
for ax in axes[:, 0]:
    ax.set_ylabel("Seasonal effect (%)")
first, last = int(summ["first_year"].min()), int(summ["last_year"].max())
fig.suptitle("Seasonality of cancer deaths by immediate cause of death, Brazil", x=0.01, ha="left", fontsize=14,
             fontweight="bold", color=ps.TEXT)
fig.text(0.01, 0.925, f"Deaths per day, STL seasonal effect, mean over {first}–{last} (band: range across years) · "
         "dashed grey: all cancer deaths · immediate cause = first code of line A of the death certificate",
         fontsize=9.5, color=ps.TEXT2)
fig.tight_layout(rect=(0, 0, 1, 0.91))
fig.savefig(sm.output[0], dpi=ps.DPI)
plt.close(fig)
# </figure>
