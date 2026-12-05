"""Replication of the spatial ExWAS across regions: figures (Snakemake script).

- exwas_replication_heatmap.png: rows = sites (config `asr.sites`), columns = exposures by domain (numbers as in the
  exposome correlation figure). Colour = number of regions whose 95% credible interval excludes 1 in the direction
  of the national estimate, signed by that direction (red = higher mortality, blue = lower; 0 = no region). Text =
  random-effects pooled RR of the five regions; * = replicated (>= `replication.min_regions` regions, none opposite);
  † = at least one region significant in the opposite direction. Bold outline = national association marked.
- exwas_replication_forest.png: the nationally marked associations: RR per national SD in each region (colours of
  plot_style.REGION_COLOURS, 95% CrI), national BYM2 estimate (black square) and pooled estimate (diamond, 95% CI);
  row label with I^2. Log x axis, weak-effect limits dashed.
Reads results/exwas_replication.tsv, results/exwas_region.tsv, results/exposome_variables.tsv.
"""
import os
import sys

import numpy as np
import pandas as pd
from matplotlib.colors import BoundaryNorm, LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "mortality"))
import plot_style as ps  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()
rep = pd.read_csv(sm.input.replication, sep="\t")
reg = pd.read_csv(sm.input.regions, sep="\t")
var = pd.read_csv(sm.input.variables, sep="\t")
sites = list(sm.config["asr"]["sites"])
regions = list(sm.config["replication"]["regions"])
k_min = int(sm.config["replication"]["min_regions"])
min_rr = float(sm.config["exwas"]["mark_min_rr"])
years = sm.config["exwas"]["years"]
exposures = [v for v in var["variable"] if v in set(rep["exposure"])]
num = {v: i + 1 for i, v in enumerate(var["variable"])}
lab = dict(zip(var["variable"], var["label"]))
dom = dict(zip(var["variable"], var["domain"]))
n_reg = reg[reg["exposure"] == ".null"].groupby("region")["n"].first()

# <figure name="exwas_replication_heatmap">
rep["signed"] = np.sign(np.log(rep["national_rr"])) * rep["regions_same_direction"]
piv = lambda col: rep.pivot(index="site", columns="exposure", values=col).reindex(index=sites, columns=exposures)
C, P, RP, OP, MK = piv("signed"), piv("pooled_rr"), piv("replicated"), piv("regions_opposite"), piv("national_marked")
k = len(regions)
cmap = LinearSegmentedColormap.from_list("div", ps.HEATMAP, N=2 * k + 1)
norm = BoundaryNorm(np.arange(-k - 0.5, k + 1.5), cmap.N)
fig, ax = plt.subplots(figsize=(16, 9.2))
im = ax.imshow(C.to_numpy(dtype=float), cmap=cmap, norm=norm, aspect="auto")
for i in range(len(sites)):
    for j in range(len(exposures)):
        txt = f"{P.iat[i, j]:.2f}" + ("*" if RP.iat[i, j] else "") + ("†" if OP.iat[i, j] > 0 else "")
        ax.text(j, i, txt, ha="center", va="center", fontsize=7.3,
                color="white" if abs(C.iat[i, j]) >= 4 else ps.TEXT)
        if MK.iat[i, j]:
            ax.add_patch(Rectangle((j - 0.47, i - 0.47), 0.94, 0.94, fill=False, edgecolor=ps.TEXT, linewidth=1.6))
ax.set_yticks(range(len(sites)), [f"{s}  ({int(rep.loc[rep['site'] == s, 'replicated'].sum())} replicated)"
                                  for s in sites], fontsize=9)
ax.tick_params(length=0)
ax.grid(False)
for s in ax.spines.values():
    s.set_visible(False)
starts = [j for j in range(len(exposures)) if j == 0 or dom[exposures[j]] != dom[exposures[j - 1]]]
for st in starts[1:]:
    ax.axvline(st - 0.5, color="white", linewidth=3)
for kk, st in enumerate(starts):
    end = starts[kk + 1] if kk + 1 < len(starts) else len(exposures)
    sub = rep[rep["exposure"].isin(exposures[st:end])]
    ax.text((st + end - 1) / 2, -0.75, f"{dom[exposures[st]]}\n{sub['replicated'].mean():.0%} · I² {sub['i2'].median():.2f}",
            ha="center", va="bottom", fontsize=8.5, fontweight="bold", color=ps.TEXT)
ax.set_xticks(range(len(exposures)), [f"{num[e]}. {lab[e]}" for e in exposures], rotation=60, ha="right",
              rotation_mode="anchor", fontsize=8.5)
cb = fig.colorbar(im, cax=fig.add_axes([0.915, 0.4, 0.012, 0.45]), ticks=range(-k, k + 1))
cb.set_ticklabels([f"{abs(t)}" + (" ↓" if t < 0 else " ↑" if t > 0 else "") for t in range(-k, k + 1)])
cb.set_label("Regions with the national direction (↑ RR > 1, ↓ RR < 1)", color=ps.TEXT2)
cb.outline.set_visible(False)
fig.suptitle(f"Replication of the spatial ExWAS in the five regions, cancer mortality {years[0]}–{years[1]}",
             x=0.02, ha="left", fontsize=14, fontweight="bold", color=ps.TEXT)
fig.text(0.02, 0.945, "BYM2 model refitted within each region (" + ", ".join(f"{r} {n_reg[r]:,}" for r in regions)
         + " municipalities), exposures per national SD · colour = regions whose 95% CrI excludes 1 in the national "
         f"direction\ntext = pooled RR of the regions (random effects) · * replicated (≥ {k_min} regions, none "
         "opposite) · † a region significant in the opposite direction · outlined = marked nationally · domain "
         "header: % replicated, median I²", fontsize=9.5, color=ps.TEXT2, va="top")
fig.subplots_adjust(left=0.14, right=0.9, top=0.84, bottom=0.3)
fig.savefig(sm.output.heatmap, dpi=ps.DPI)
plt.close(fig)
# </figure>

# <figure name="exwas_replication_forest">
mk = rep[rep["national_marked"]].copy()
mk["site_order"] = mk["site"].map({s: i for i, s in enumerate(sites)})
mk = mk.sort_values(["site_order", "national_rr"]).reset_index(drop=True)
fig, ax = plt.subplots(figsize=(11, 0.75 * len(mk) + 2.4))
for x in (1 / min_rr, min_rr):
    ax.axvline(x, color=ps.TEXT2, linestyle="--", linewidth=0.8)
ax.axvline(1, color=ps.TEXT, linewidth=0.8)
offs = np.linspace(-0.3, 0.3, len(regions))
for i, row in mk.iterrows():
    g = reg[(reg["site"] == row["site"]) & (reg["exposure"] == row["exposure"])].set_index("region")
    for off, r in zip(offs, regions):
        if r not in g.index or pd.isna(g.loc[r, "rr"]):
            continue
        ax.hlines(i + off, g.loc[r, "rr_lo"], g.loc[r, "rr_hi"], color=ps.REGION_COLOURS[r], linewidth=1.4)
        ax.plot(g.loc[r, "rr"], i + off, "o", color=ps.REGION_COLOURS[r], markersize=5)
    ax.hlines(i + 0.45, row["pooled_lo"], row["pooled_hi"], color=ps.TEXT, linewidth=1.2)
    ax.plot(row["pooled_rr"], i + 0.45, "D", color="white", markeredgecolor=ps.TEXT, markersize=6.5, zorder=3)
    ax.plot(row["national_rr"], i - 0.45, "s", color=ps.TEXT, markersize=5.5, zorder=3)
for i in range(1, len(mk)):
    ax.axhline(i - 0.5, color=ps.GRID, linewidth=0.8)
ax.set_yticks(range(len(mk)), [f"{r.site.split(' (')[0]} × {num[r.exposure]}. {lab[r.exposure].split(' (')[0]}"
                               f"\nI² {r.i2:.2f} · {r.regions_same_direction}/{r.regions} regions"
                               for r in mk.itertuples()], fontsize=8.5)
ax.set_ylim(len(mk) - 0.4, -0.6)
ax.set_xscale("log")
ticks = [t for t in [0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.1, 1.25, 1.5, 2] if ax.get_xlim()[0] <= t <= ax.get_xlim()[1]]
ax.set_xticks(ticks, [f"{t:g}" for t in ticks])
ax.minorticks_off()
ax.grid(axis="y", visible=False)
ax.set_xlabel("Rate ratio per 1 national SD of the exposure (95% interval, log scale)", color=ps.TEXT2)
handles = [Line2D([], [], marker="o", color=ps.REGION_COLOURS[r], label=r, markersize=5) for r in regions] + [
    Line2D([], [], marker="s", linestyle="", color=ps.TEXT, label="Brazil (national model)", markersize=5.5),
    Line2D([], [], marker="D", color=ps.TEXT, markerfacecolor="white", label="Pooled regions (random effects)",
           markersize=6.5)]
ax.legend(handles=handles, frameon=False, fontsize=8.5, loc="upper center", bbox_to_anchor=(0.4, -0.045),
          ncol=4)
ps.title(ax, "Nationally marked associations, region by region",
         f"Spatial ExWAS (BYM2) refitted within each region, {years[0]}–{years[1]} · dashed: weak-effect limits "
         f"{1 / min_rr:.2f} and {min_rr:g}")
fig.tight_layout()
fig.savefig(sm.output.forest, dpi=ps.DPI)
plt.close(fig)
# </figure>
