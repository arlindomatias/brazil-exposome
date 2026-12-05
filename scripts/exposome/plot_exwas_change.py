"""Change design figures (Snakemake script).

1. plots/exwas_change_heatmap.png: two panels, main model (change adjusted for the 2000 level) and the model
   without the level; rate ratio of the change in SMR (period 2 vs 1) per 1 SD (of the census-1 level)
   of change in each exposure, rows = cancer sites (config `asr.sites` order), columns = exposures grouped by domain
   (order and numbers of results/exposome_variables.tsv); heatmap palette of plot_style (log scale, each arm scaled
   to its own extreme); * = Benjamini-Hochberg q < `exposome.alpha` and RR >= `exwas.mark_min_rr` or <= 1 / that.
2. plots/exwas_change_vs_cross.png: one panel per site, log RR of the change design vs log RR of the cross-sectional
   adjusted ExWAS (results/exwas.tsv, copied into the change table), main change model, points coloured by domain, identity line.
"""
import os
import sys

import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "mortality"))
import plot_style as ps  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()
res = pd.read_csv(sm.input.table, sep="\t")
var = pd.read_csv(sm.input.variables, sep="\t")
alpha = float(sm.config["exposome"]["alpha"])
min_rr = float(sm.config["exwas"]["mark_min_rr"])
periods = [f"{p[0]}–{p[1]}" for p in sm.config["change"]["periods"]]
years = sm.config["change"]["exposure_years"]
sites = list(sm.config["asr"]["sites"])
exposures = [v for v in var["variable"] if v in set(res["exposure"])]
num = {v: i + 1 for i, v in enumerate(var["variable"])}
lab = dict(zip(var["variable"], var["label"]))
dom = dict(zip(var["variable"], var["domain"]))

# <figure name="exwas_change_heatmap">
models = [("change_baseline", "Main model: change in the exposure, adjusted for its 2000 level"),
          ("change", "Without the 2000 level: the change mostly stands for the starting level (convergence)")]
mats = {m: res[res["model"] == m].pivot(index="site", columns="exposure", values="rr")
        .reindex(index=sites, columns=exposures) for m, _ in models}
qs = {m: res[res["model"] == m].pivot(index="site", columns="exposure", values="q_bh")
      .reindex(index=sites, columns=exposures) for m, _ in models}
logs = np.log(np.stack([mats[m].to_numpy() for m, _ in models]))
cmap = LinearSegmentedColormap.from_list("div", ps.HEATMAP)
norm = TwoSlopeNorm(0, np.nanmin(logs), np.nanmax(logs))
fig, axes = plt.subplots(2, 1, figsize=(14, 15), sharex=True)
for ax, (m, title), L in zip(axes, models, logs):
    im = ax.imshow(L, cmap=cmap, norm=norm, aspect="auto")
    for i in range(len(sites)):
        for j in range(len(exposures)):
            mark = qs[m].iat[i, j] < alpha and abs(L[i, j]) >= np.log(min_rr) - 1e-12
            ax.text(j, i, f"{mats[m].iat[i, j]:.2f}" + ("*" if mark else ""), ha="center", va="center",
                    fontsize=7.5, color="white" if abs(norm(L[i, j]) - 0.5) > 0.33 else ps.TEXT)
    ax.set_yticks(range(len(sites)), sites, fontsize=9)
    ax.tick_params(length=0)
    ax.grid(False)
    for sp in ax.spines.values():
        sp.set_visible(False)
    starts = [j for j in range(len(exposures)) if j == 0 or dom[exposures[j]] != dom[exposures[j - 1]]]
    for st in starts[1:]:
        ax.axvline(st - 0.5, color="white", linewidth=3)
    for k, st in enumerate(starts):
        end = starts[k + 1] if k + 1 < len(starts) else len(exposures)
        ax.text((st + end - 1) / 2, -0.7, dom[exposures[st]], ha="center", va="bottom", fontsize=9,
                fontweight="bold", color=ps.TEXT)
    ax.set_title(title, loc="left", fontsize=11, color=ps.TEXT, pad=24)
axes[-1].set_xticks(range(len(exposures)), [f"{num[e]}. {lab[e]}" for e in exposures], rotation=60, ha="right",
                    rotation_mode="anchor", fontsize=8.5)
cb = fig.colorbar(im, cax=fig.add_axes([0.915, 0.45, 0.012, 0.35]))
ticks = [t for t in [0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.1, 1.2, 1.3, 1.5] if norm.vmin <= np.log(t) <= norm.vmax]
cb.set_ticks(np.log(ticks), labels=[f"{t:g}" for t in ticks])
cb.set_label("Rate ratio of the SMR change per 1 SD of exposure change", color=ps.TEXT2)
cb.outline.set_visible(False)
fig.suptitle(f"Change design: change in cancer SMR ({periods[0]} → {periods[1]}) vs change in the exposome "
             f"({years[0]} → {years[1]})", x=0.02, ha="left", fontsize=14, fontweight="bold", color=ps.TEXT)
fig.text(0.02, 0.965, "Conditional Poisson (binomial) model per site × exposure: fixed municipal characteristics cancel; "
         "adjusted for state (state-specific trends) and the change in death-certificate indicators\n"
         f"rate ratio per 1 SD of the {years[0]} level (log scale for skewed exposures) · state-clustered 95% CI · "
         f"* RR ≥ {min_rr:g} or ≤ {1 / min_rr:.2f} and Benjamini–Hochberg q < {alpha} · numbers as in the exposome "
         "correlation figure", fontsize=9.5, color=ps.TEXT2, va="top")
fig.subplots_adjust(left=0.12, right=0.9, top=0.9, bottom=0.17, hspace=0.18)
fig.savefig(sm.output.heatmap, dpi=ps.DPI)
plt.close(fig)
# </figure>

# <figure name="exwas_change_vs_cross">
domains = list(dict.fromkeys(dom[e] for e in exposures))
colour = dict(zip(domains, ps.PALETTE))
d = res[res["model"] == "change_baseline"].dropna(subset=["rr_cross"]).assign(x=lambda t: np.log(t["rr_cross"]), y=lambda t: np.log(t["rr"]))
lim = np.nanmax(np.abs(d[["x", "y"]].to_numpy())) * 1.08
ticks = [t for t in [0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.1, 1.25, 1.5] if abs(np.log(t)) <= lim]
ncol = 4
nrow = int(np.ceil(len(sites) / ncol))
fig, axes = plt.subplots(nrow, ncol, figsize=(13, 3.3 * nrow), sharex=True, sharey=True)
for ax, site in zip(axes.flat, sites):
    g = d[d["site"] == site]
    ax.axhline(0, color=ps.TEXT2, linewidth=0.6)
    ax.axvline(0, color=ps.TEXT2, linewidth=0.6)
    ax.plot([-lim, lim], [-lim, lim], color=ps.TEXT2, linewidth=0.8, linestyle="--")
    ax.scatter(g["x"], g["y"], s=22, c=[colour[x] for x in g["domain"]], edgecolor="white", linewidth=0.4, zorder=3)
    r = np.corrcoef(g["x"], g["y"])[0, 1]
    same = np.mean(np.sign(g["x"]) == np.sign(g["y"]))
    ax.set_title(site, fontsize=10, loc="left", color=ps.TEXT)
    ax.text(0.97, 0.04, f"r = {r:.2f}\nsame sign {same:.0%}", transform=ax.transAxes, ha="right", va="bottom",
            fontsize=8, color=ps.TEXT2)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_xticks(np.log(ticks), [f"{t:g}" for t in ticks], fontsize=8)
    ax.set_yticks(np.log(ticks), [f"{t:g}" for t in ticks], fontsize=8)
for ax in axes.flat[len(sites):]:
    ax.axis("off")
spare = axes.flat[len(sites)] if len(sites) < nrow * ncol else None
handles = [Line2D([], [], marker="o", linestyle="", markersize=7, markerfacecolor=colour[x], markeredgecolor="white",
                  label=x) for x in domains]
if spare is not None:
    spare.legend(handles=handles, loc="center", frameon=False, fontsize=9, title="Domain")
for ax in axes[-1]:
    ax.set_xlabel("Cross-sectional ExWAS RR", fontsize=9)
for ax in axes[:, 0]:
    ax.set_ylabel("Change-design RR", fontsize=9)
fig.suptitle("Change design vs cross-sectional ExWAS, by cancer site", x=0.02, ha="left", fontsize=14,
             fontweight="bold", color=ps.TEXT)
fig.text(0.02, 0.955, f"Each point is one exposure: RR per 1 SD of the {years[0]} level (log scale); dashed = identity. "
         "Change design: main model (adjusted for the 2000 level).\nCross-sectional: level in 2000 vs SMR 2015–2024, "
         "adjusted for state and certificate indicators.",
         fontsize=9.5, color=ps.TEXT2, va="top")
fig.subplots_adjust(left=0.07, right=0.98, top=0.86, bottom=0.07, hspace=0.35, wspace=0.12)
fig.savefig(sm.output.versus, dpi=ps.DPI)
plt.close(fig)
# </figure>
