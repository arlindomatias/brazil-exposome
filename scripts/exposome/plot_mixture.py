"""Quantile g-computation figure: joint effect of the deprivation mixture and the exposure weights (Snakemake script).

Left: rate ratio per quantile of every mixture exposure together (exp(psi), 95% CI, cluster-robust), one row per
cancer site (config `asr.sites`), log x axis, with the weak-effect limits of the ExWAS (`exwas.mark_min_rr`) dashed.
Right: signed weights (positive weight for exposures that raise mortality, minus the negative weight for those
that lower it; each direction sums to 1 in absolute value), exposures grouped by domain, heatmap palette of
plot_style (red = raises, blue = lowers).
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
res = pd.read_csv(sm.input.table, sep="\t")
w = pd.read_csv(sm.input.weights, sep="\t")
var = pd.read_csv(sm.input.variables, sep="\t")

# <figure name="mixture_qgcomp">
sites = list(sm.config["asr"]["sites"])
res = res.set_index("site").loc[sites]
num = {v: i + 1 for i, v in enumerate(var["variable"])}          # numbers as in the correlation figures
mix = [v for v in var["variable"] if v in set(w["exposure"])]
lab = dict(zip(var["variable"], var["label"]))
dom = dict(zip(var["variable"], var["domain"]))
rev = set(w.loc[w["reversed"], "exposure"])
W = (w.assign(signed=np.where(w["direction"] == "positive", w["weight"], -w["weight"]))
     .pivot(index="site", columns="exposure", values="signed").reindex(index=sites, columns=mix))
min_rr = float(sm.config["exwas"]["mark_min_rr"])
q = int(res["quantiles"].iloc[0])

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(17, 9.4), gridspec_kw={"width_ratios": [1, 2.6], "wspace": 0.06})
yy = np.arange(len(sites))
for x in (1 / min_rr, min_rr):
    ax1.axvline(x, color=ps.TEXT2, linestyle="--", linewidth=0.8)
ax1.axvline(1, color=ps.TEXT, linewidth=0.8)
ax1.hlines(yy, res["rr_quantile_lo"], res["rr_quantile_hi"], color=ps.TEXT, linewidth=1.6)
ax1.plot(res["rr_quantile"], yy, "o", color=ps.PALETTE[0], markersize=7, zorder=3)
ax1.set_xscale("log")
ticks = [0.7, 0.8, 0.9, 1, 1.1, 1.2, 1.4]
ax1.set_xticks(ticks, [f"{t:g}" for t in ticks])
ax1.minorticks_off()
ax1.set_yticks(yy, sites, fontsize=9.5)
ax1.set_ylim(len(sites) - 0.5, -0.5)
ax1.set_xlabel("Rate ratio when every exposure is one quantile\nmore deprived (95% CI, log scale)", color=ps.TEXT2)
ax1.set_title("Joint effect, per quantile", loc="left", fontsize=11, color=ps.TEXT, pad=22)

cmap = LinearSegmentedColormap.from_list("div", ps.HEATMAP)
M = W.to_numpy()
norm = TwoSlopeNorm(0, np.nanmin(M), np.nanmax(M))
im = ax2.imshow(M, cmap=cmap, norm=norm, aspect="auto")
for i in range(len(sites)):
    for j in range(len(mix)):
        v = M[i, j]
        ax2.text(j, i, f"{v:+.2f}".replace("0.", "."), ha="center", va="center", fontsize=7,
                 color="white" if abs(norm(v) - 0.5) > 0.33 else ps.TEXT)
ax2.set_yticks(yy, [""] * len(sites))
ax2.set_xticks(range(len(mix)), [f"{num[v]}. {lab[v]}" + (" (rev.)" if v in rev else "") for v in mix],
               rotation=60, ha="right", rotation_mode="anchor", fontsize=8.5)
ax2.tick_params(length=0)
ax2.grid(False)
for s in ax2.spines.values():
    s.set_visible(False)
starts = [j for j in range(len(mix)) if j == 0 or dom[mix[j]] != dom[mix[j - 1]]]
for st in starts[1:]:
    ax2.axvline(st - 0.5, color="white", linewidth=3)
for k, st in enumerate(starts):
    end = starts[k + 1] if k + 1 < len(starts) else len(mix)
    ax2.text((st + end - 1) / 2, -0.75, dom[mix[st]], ha="center", va="bottom", fontsize=9, fontweight="bold",
             color=ps.TEXT)
ax2.set_title("Weights: share of the positive (red) or negative (blue) part of the joint effect", loc="left",
              fontsize=11, color=ps.TEXT, pad=22)
cb = fig.colorbar(im, cax=fig.add_axes([0.925, 0.4, 0.01, 0.45]))
cb.set_label("Signed weight", color=ps.TEXT2)
cb.outline.set_visible(False)
years = sm.config["exwas"]["years"]
fig.suptitle(f"Mixture model of the municipal exposome: quantile g-computation, cancer mortality {years[0]}–{years[1]}",
             x=0.02, ha="left", fontsize=14, fontweight="bold", color=ps.TEXT)
fig.text(0.02, 0.945, f"{len(mix)} exposures in {q} quantiles, oriented so that higher = more deprived ((rev.) = "
         "reversed) · one negative binomial model per site, offset = expected deaths, adjusted for state, climate "
         f"and death-certificate indicators\ndashed lines: RR {1 / min_rr:.2f} and {min_rr:g} (weak effect) · "
         "numbers as in the exposome correlation figures", fontsize=9.5, color=ps.TEXT2, va="top")
fig.subplots_adjust(left=0.1, right=0.915, top=0.84, bottom=0.31)
fig.savefig(sm.output[0], dpi=ps.DPI)
plt.close(fig)
# </figure>
