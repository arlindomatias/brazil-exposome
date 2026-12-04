"""Figures crossing the municipal cancer death rate with municipal income (Snakemake script).

- income_municipality_map: national population-weighted income group of each municipality, one map per
  census year (same layout as asr_municipality_map); grey = no income (municipality created later);
- asr_by_income: left, age-standardised rate of each national income group, Brazil, both map years;
  right, rate ratio richest / poorest group for Brazil and within each region (log scale).
Reads results/asr_income_municipality.tsv, results/asr_by_income_group.tsv, results/asr_income_summary.tsv
and the IBGE meshes in cache/.
"""
import os
import sys

import numpy as np
import pandas as pd
from matplotlib.collections import PolyCollection
from matplotlib.patches import Patch

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.scriptdir)
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "geo"))
import plot_style as ps  # noqa: E402
from mesh import load_mesh  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()
cfg = sm.config["income"]
pairs = {int(k): int(v) for k, v in cfg["pairs"].items()}
K = int(cfg["groups"])
mun = pd.read_csv(sm.input.municipality, sep="\t", dtype={"mun": str})
grp = pd.read_csv(sm.input.groups, sep="\t")
summ = pd.read_csv(sm.input.summary, sep="\t")
codes, shapes, state_lines = load_mesh(sm.input.municipalities, sm.input.states)
GROUP_LABEL = {1: "poorest", K: "richest"}

# <figure name="income_municipality_map">
# Orange ordinal ramp (one hue, validated: monotone lightness, light end >= 2:1 on white); grey = no income
RAMP = ["#f5a06f", "#ed7d3e", "#d55c1c", "#a84413", "#722b0b"][:K]
NO_DATA = "#e6e6e6"
fig, axes = plt.subplots(1, len(pairs), figsize=(14, 7.4))
for ax, (year, inc_year) in zip(axes, pairs.items()):
    a = mun[mun["year"] == year].set_index("mun")["group_national"]
    g = grp[(grp["year"] == year) & (grp["area"] == "Brazil")].set_index("group")
    polys, colours = [], []
    for code, rs in zip(codes, shapes):
        c = RAMP[int(a[code]) - 1] if code in a.index else NO_DATA
        polys += rs
        colours += [c] * len(rs)
    ax.add_collection(PolyCollection(polys, facecolors=colours, edgecolors="none"))
    ax.add_collection(PolyCollection(state_lines, facecolors="none", edgecolors="white", linewidths=0.6))
    ax.autoscale_view()
    ax.set_aspect(1 / np.cos(np.radians(15)))
    ax.axis("off")
    unit = "R$ at 2010 prices" if inc_year == 2000 else "R$ of 2022"
    ax.set_title(f"Income {inc_year}", fontsize=16, loc="left", color=ps.TEXT, pad=20)
    ax.text(0, 1.0, f"Poorest fifth ≤ {g.loc[1, 'income_max']:,.0f}, richest fifth ≥ {g.loc[K, 'income_min']:,.0f} "
            f"({unit}) · population of {year}", transform=ax.transAxes, fontsize=9, color=ps.TEXT2, va="bottom")
handles = [Patch(facecolor=c, label=f"{i}" + (f" ({GROUP_LABEL[i]})" if i in GROUP_LABEL else ""))
           for i, c in enumerate(RAMP, start=1)] + [Patch(facecolor=NO_DATA, label="No income data")]
fig.legend(handles=handles, loc="lower center", ncol=len(handles), frameon=False, fontsize=9.5, labelcolor=ps.TEXT,
           title="Income group of the municipality (population-weighted fifths of mean household income per capita)",
           title_fontproperties={"size": 10}, handlelength=1.6, bbox_to_anchor=(0.5, 0.0))
fig.suptitle("Mean household income per capita by municipality, Brazil", x=0.02, ha="left", fontsize=14,
             fontweight="bold", color=ps.TEXT)
fig.text(0.02, 0.925, "2000: Atlas do Desenvolvimento Humano (census 2000) · 2022: Census 2022, preliminary · "
         "each group holds about a fifth of the population", fontsize=9.5, color=ps.TEXT2)
fig.tight_layout(rect=(0, 0.07, 1, 0.9))
fig.savefig(sm.output.map, dpi=ps.DPI)
plt.close(fig)
# </figure>

# <figure name="asr_by_income">
YEAR_COLOUR = dict(zip(pairs, [ps.PALETTE[0], ps.PALETTE[1]]))
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5.2), gridspec_kw={"width_ratios": [1, 1.1]})
offset = dict(zip(pairs, [-0.08, 0.08]))
for year, inc_year in pairs.items():
    g = grp[(grp["year"] == year) & (grp["area"] == "Brazil")].sort_values("group")
    x = g["group"] + offset[year]
    ax1.vlines(x, g["asr_lo"], g["asr_hi"], color=YEAR_COLOUR[year], linewidth=1.6)
    ax1.plot(x, g["asr"], color=YEAR_COLOUR[year], linewidth=2, marker="o", markersize=7,
             markeredgecolor="white", markeredgewidth=1.5, label=f"Deaths {year} · income {inc_year}")
ax1.set_xticks(range(1, K + 1), [f"{i}\n{GROUP_LABEL.get(i, '')}" for i in range(1, K + 1)])
ax1.set_xlabel("Income group of the municipality (fifths of the population)")
ax1.set_ylabel("Age-standardised deaths per 100,000")
ax1.set_ylim(bottom=0)
ax1.legend(frameon=False, fontsize=9, loc="lower right")
ps.title(ax1, "Cancer death rate by municipal income, Brazil", "Both sexes · Segi–Doll standard · 95% CI")

areas = ["Brazil"] + [a for a in summ["area"].drop_duplicates() if a != "Brazil"]
y = np.arange(len(areas))[::-1]
for year in pairs:
    s = summ[summ["year"] == year].set_index("area").loc[areas]
    yy = y + (0.12 if year == min(pairs) else -0.12)
    ax2.hlines(yy, s["rr_lo"], s["rr_hi"], color=YEAR_COLOUR[year], linewidth=1.6)
    ax2.scatter(s["rate_ratio_top_bottom"], yy, s=48, color=YEAR_COLOUR[year], edgecolor="white", linewidth=1.2,
                zorder=3, label=str(year))
ax2.axvline(1, color=ps.REFERENCE, linewidth=1)
ax2.set_xscale("log")
ax2.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:g}"))
ax2.set_xticks([0.75, 1, 1.5, 2, 3, 4, 6])
ax2.xaxis.set_minor_formatter(plt.NullFormatter())
ax2.set_xlim(0.7, 8)
ax2.set_yticks(y, areas)
ax2.grid(axis="x", color=ps.GRID)
ax2.grid(axis="y", visible=False)
ax2.set_xlabel("Rate ratio, richest / poorest fifth (log scale)")
ax2.legend(frameon=False, fontsize=9, loc="lower right", title="Deaths", title_fontsize=9)
ps.title(ax2, "Richest vs poorest fifth, by region", "Regions: fifths within the region · 95% CI")
fig.tight_layout()
fig.savefig(sm.output.ratio, dpi=ps.DPI)
plt.close(fig)
# </figure>
