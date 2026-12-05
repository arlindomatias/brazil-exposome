"""Non-linear ExWAS figures (Snakemake script).

Reads results/exwas_nonlinear.tsv and results/exwas_nonlinear_curves.tsv (exwas_nonlinear.py).

- exwas_nonlinear_heatmap.png: delta AIC (linear - spline) per site x exposure; HEATMAP palette with TwoSlopeNorm
  centred on 0 (red = spline better); * = delta AIC > config `nonlinear.delta_aic`.
- exwas_nonlinear_curves.png: small multiples, rows = sites, columns = config `nonlinear.plot_exposures`; x = exposure
  percentile among municipalities, y = rate ratio vs the median municipality (log scale, shared within a row);
  spline with 95% band, linear ExWAS dashed; panel text = delta AIC.
"""
import os
import sys

import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.ticker import FixedLocator

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "mortality"))
import plot_style as ps  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()
res = pd.read_csv(sm.input.table, sep="\t")
cur = pd.read_csv(sm.input.curves, sep="\t")
var = pd.read_csv(sm.input.variables, sep="\t")
cfg = sm.config["nonlinear"]
years = sm.config["exwas"]["years"]
thr = float(cfg["delta_aic"])
sites = list(sm.config["asr"]["sites"])
num = {v: i + 1 for i, v in enumerate(var["variable"])}          # same numbers as the correlation figure
lab = dict(zip(var["variable"], var["label"]))
dom = dict(zip(var["variable"], var["domain"]))

# <figure name="exwas_nonlinear_heatmap">
exposures = [v for v in var["variable"] if v in set(res["exposure"])]
M = res.pivot(index="site", columns="exposure", values="delta_aic").reindex(index=sites, columns=exposures)
cmap = LinearSegmentedColormap.from_list("div", ps.HEATMAP)
norm = TwoSlopeNorm(0, min(np.nanmin(M.to_numpy()), -1e-3), np.nanmax(M.to_numpy()))
fig, ax = plt.subplots(figsize=(16, 9.2))
im = ax.imshow(M.to_numpy(), cmap=cmap, norm=norm, aspect="auto")
for i in range(len(sites)):
    for j in range(len(exposures)):
        v = M.iat[i, j]
        ax.text(j, i, f"{v:.0f}" + ("*" if v > thr else ""), ha="center", va="center", fontsize=7.5,
                color="white" if abs(norm(v) - 0.5) > 0.33 else ps.TEXT)
ax.set_yticks(range(len(sites)), sites, fontsize=9)
ax.tick_params(length=0)
ax.grid(False)
for s in ax.spines.values():
    s.set_visible(False)
starts = [j for j in range(len(exposures)) if j == 0 or dom[exposures[j]] != dom[exposures[j - 1]]]
for st in starts[1:]:
    ax.axvline(st - 0.5, color="white", linewidth=3)
for k, st in enumerate(starts):
    end = starts[k + 1] if k + 1 < len(starts) else len(exposures)
    ax.text((st + end - 1) / 2, -0.75, dom[exposures[st]], ha="center", va="bottom", fontsize=9, fontweight="bold",
            color=ps.TEXT)
ax.set_xticks(range(len(exposures)), [f"{num[e]}. {lab[e]}" for e in exposures], rotation=60, ha="right",
              rotation_mode="anchor", fontsize=8.5)
cb = fig.colorbar(im, cax=fig.add_axes([0.915, 0.4, 0.012, 0.45]))
cb.set_label("ΔAIC (linear − spline)", color=ps.TEXT2)
cb.outline.set_visible(False)
fig.suptitle(f"Are the exposure–mortality associations linear? Brazilian municipalities, {years[0]}–{years[1]}",
             x=0.02, ha="left", fontsize=14, fontweight="bold", color=ps.TEXT)
fig.text(0.02, 0.945, "Negative binomial ExWAS (offset = expected deaths, adjusted for state and death-certificate "
         f"indicators): natural cubic spline ({cfg['df']} df) vs linear term\nΔAIC > 0 = spline fits better · "
         f"* ΔAIC > {thr:g} (strong evidence of a non-linear shape) · numbers as in the exposome correlation figure",
         fontsize=9.5, color=ps.TEXT2, va="top")
fig.subplots_adjust(left=0.1, right=0.9, top=0.85, bottom=0.3)
fig.savefig(sm.output.heatmap, dpi=ps.DPI)
plt.close(fig)
# </figure>

# <figure name="exwas_nonlinear_curves">
plot_exp = list(cfg["plot_exposures"])
dA = res.set_index(["site", "exposure"])["delta_aic"]
fig, axes = plt.subplots(len(sites), len(plot_exp), figsize=(2.6 * len(plot_exp) + 1.6, 1.75 * len(sites)),
                         sharex=True, sharey="row")
for i, site in enumerate(sites):
    for j, e in enumerate(plot_exp):
        ax = axes[i, j]
        c = cur[(cur["site"] == site) & (cur["exposure"] == e)]
        sp, li = c[c["model"] == "spline"], c[c["model"] == "linear"]
        colour = ps.PALETTE[0]
        ax.fill_between(sp["percentile"], sp["rr_lo"], sp["rr_hi"], color=colour, alpha=0.2, linewidth=0)
        ax.plot(sp["percentile"], sp["rr"], color=colour, linewidth=1.6)
        ax.plot(li["percentile"], li["rr"], color=ps.TEXT2, linewidth=1, linestyle="--")
        ax.axhline(1, color=ps.TEXT2, linewidth=0.6)
        ax.set_yscale("log")
        ax.yaxis.set_major_locator(FixedLocator([0.25, 0.33, 0.5, 0.67, 0.8, 1, 1.25, 1.5, 2, 3, 4]))
        ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:g}"))
        ax.yaxis.set_minor_formatter(plt.NullFormatter())
        ax.tick_params(labelsize=7)
        d = dA[(site, e)]
        ax.text(0.03, 0.95, f"ΔAIC {d:.0f}", transform=ax.transAxes, fontsize=7, va="top",
                fontweight="bold" if d > thr else "normal", color=ps.TEXT if d > thr else ps.TEXT2)
        if i == 0:
            ax.set_title(f"{num[e]}. {lab[e]}", fontsize=8.5, loc="center", fontweight="bold")
        if j == 0:
            ax.set_ylabel(site, fontsize=8.5, rotation=0, ha="right", va="center")
        if i == len(sites) - 1:
            ax.set_xlabel("Percentile among municipalities", fontsize=7.5)
        ax.grid(axis="both", linewidth=0.5)
fig.suptitle(f"Exposure–response curves of cancer mortality, Brazilian municipalities, {years[0]}–{years[1]}",
             x=0.02, y=0.995, ha="left", fontsize=14, fontweight="bold", color=ps.TEXT)
fig.text(0.02, 0.982, "Rate ratio vs the municipality at the exposure median (log scale) · solid = natural cubic spline "
         f"({cfg['df']} df) with 95% band (state-clustered) · dashed = linear ExWAS · bold ΔAIC > {thr:g}",
         fontsize=9.5, color=ps.TEXT2, va="top")
fig.subplots_adjust(left=0.13, right=0.99, top=0.945, bottom=0.04, hspace=0.25, wspace=0.12)
fig.savefig(sm.output.curves, dpi=ps.DPI)
plt.close(fig)
# </figure>
