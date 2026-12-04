"""ExWAS heatmap: adjusted rate ratio per 1 SD of each exposure, by cancer site (Snakemake script).

Reads results/exwas.tsv (adjusted model: state fixed effects + death-certificate indicators). Rows = cancer sites (config `asr.sites`
order), columns = exposures grouped by domain (order of results/exposome_variables.tsv). Colour = log rate
ratio with the heatmap palette of plot_style (blue < 1 < red, each arm scaled to its own extreme, '); cell text = RR, * = Benjamini-Hochberg q < config `exposome.alpha` and
RR >= `exwas.mark_min_rr` or <= 1 / mark_min_rr.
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
var = pd.read_csv(sm.input.variables, sep="\t")
alpha = float(sm.config["exposome"]["alpha"])
min_rr = float(sm.config["exwas"]["mark_min_rr"])
years = sm.config["exwas"]["years"]

# <figure name="exwas_heatmap">
sites = list(sm.config["asr"]["sites"])
exposures = [v for v in var["variable"] if v in set(res["exposure"])]
num = {v: i + 1 for i, v in enumerate(var["variable"])}          # same numbers as the correlation figure
lab = dict(zip(var["variable"], var["label"]))
dom = dict(zip(var["variable"], var["domain"]))
models = [("adjusted", "Adjusted for state and death-certificate indicators")]


def grid(model, column):
    return (res[res["model"] == model].pivot(index="site", columns="exposure", values=column)
            .reindex(index=sites, columns=exposures))


mats = {m: grid(m, "rr") for m, _ in models}
qs = {m: grid(m, "q_bh") for m, _ in models}
logs = np.log(np.stack([mats[m].to_numpy() for m, _ in models]))
cmap = LinearSegmentedColormap.from_list("div", ps.HEATMAP)
norm = TwoSlopeNorm(0, np.nanmin(logs), np.nanmax(logs))
fig, ax = plt.subplots(figsize=(16, 9.2))
axes = [ax]
for ax, (m, title), L in zip(axes, models, logs):
    im = ax.imshow(L, cmap=cmap, norm=norm, aspect="auto")
    for i in range(len(sites)):
        for j in range(len(exposures)):
            rr, q = mats[m].iat[i, j], qs[m].iat[i, j]
            ax.text(j, i, f"{rr:.2f}" + ("*" if q < alpha and abs(np.log(rr)) >= np.log(min_rr) - 1e-12 else ""), ha="center", va="center", fontsize=7.5,
                    color="white" if abs(norm(L[i, j]) - 0.5) > 0.33 else ps.TEXT)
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
        ax.text((st + end - 1) / 2, -0.75, dom[exposures[st]], ha="center", va="bottom", fontsize=9,
                fontweight="bold", color=ps.TEXT)
axes[-1].set_xticks(range(len(exposures)), [f"{num[e]}. {lab[e]}" for e in exposures], rotation=60, ha="right",
                   rotation_mode="anchor", fontsize=8.5)
cb = fig.colorbar(im, cax=fig.add_axes([0.915, 0.4, 0.012, 0.45]))
ticks = [t for t in [0.6, 0.7, 0.8, 0.9, 1, 1.1, 1.2, 1.3, 1.5] if np.log(t) >= norm.vmin and np.log(t) <= norm.vmax]
cb.set_ticks(np.log(ticks), labels=[f"{t:g}" for t in ticks])
cb.set_label("Rate ratio per 1 SD of the exposure", color=ps.TEXT2)
cb.outline.set_visible(False)
fig.suptitle(f"Exposome-wide association study of cancer mortality, Brazilian municipalities, {years[0]}–{years[1]}",
             x=0.02, ha="left", fontsize=14, fontweight="bold", color=ps.TEXT)
fig.text(0.02, 0.945, "Negative binomial model per site × exposure, offset = expected deaths (age and sex), adjusted for "
         "state and death-certificate indicators\nrate ratio "
         "per 1 SD (log scale for skewed exposures) · state-clustered 95% CI · "
         f"* RR ≥ {min_rr:g} or ≤ {1 / min_rr:.2f} and Benjamini–Hochberg q < {alpha} · numbers as in the exposome correlation figure", fontsize=9.5,
         color=ps.TEXT2, va="top")
fig.subplots_adjust(left=0.1, right=0.9, top=0.85, bottom=0.3)
fig.savefig(sm.output[0], dpi=ps.DPI)
plt.close(fig)
# </figure>
