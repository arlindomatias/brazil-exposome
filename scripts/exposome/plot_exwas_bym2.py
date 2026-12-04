"""Spatial ExWAS (BYM2) figures (Snakemake script).

- exwas_bym2_heatmap.png: rate ratio per 1 SD from the BYM2 models, same layout and colours as exwas_heatmap.png
  (rows = sites of config `asr.sites`, columns = exposures by domain, numbers as in the exposome correlation figure);
  * = 95% credible interval excludes 1 and RR >= `exwas.mark_min_rr` or <= 1 / it. Row labels carry phi (share of
  the BYM2 variance that is spatially structured, null model).
- exwas_bym2_vs_nb.png: log RR of the BYM2 model against the non-spatial ExWAS (NB2 + state fixed effects), one
  point per site x exposure, coloured by domain; identity line; dashed lines at the weak-effect limits.
Reads results/exwas_bym2.tsv and results/exposome_variables.tsv.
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
min_rr = float(sm.config["exwas"]["mark_min_rr"])
years = sm.config["exwas"]["years"]
sites = list(sm.config["asr"]["sites"])
null = res[res["exposure"] == ".null"].set_index("site")
res = res[res["exposure"] != ".null"]
exposures = [v for v in var["variable"] if v in set(res["exposure"])]
num = {v: i + 1 for i, v in enumerate(var["variable"])}
lab = dict(zip(var["variable"], var["label"]))
dom = dict(zip(var["variable"], var["domain"]))

# <figure name="exwas_bym2_heatmap">
R = res.pivot(index="site", columns="exposure", values="rr").reindex(index=sites, columns=exposures)
M = res.pivot(index="site", columns="exposure", values="marked").reindex(index=sites, columns=exposures)
L = np.log(R.to_numpy())
cmap = LinearSegmentedColormap.from_list("div", ps.HEATMAP)
norm = TwoSlopeNorm(0, np.nanmin(L), np.nanmax(L))
fig, ax = plt.subplots(figsize=(16, 9.2))
im = ax.imshow(L, cmap=cmap, norm=norm, aspect="auto")
for i in range(len(sites)):
    for j in range(len(exposures)):
        ax.text(j, i, f"{R.iat[i, j]:.2f}" + ("*" if M.iat[i, j] else ""), ha="center", va="center", fontsize=7.5,
                color="white" if abs(norm(L[i, j]) - 0.5) > 0.33 else ps.TEXT)
ax.set_yticks(range(len(sites)), [f"{s}  (φ {null.loc[s, 'phi']:.2f})" for s in sites], fontsize=9)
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
ticks = [t for t in [0.6, 0.7, 0.8, 0.9, 1, 1.1, 1.2, 1.3, 1.5] if norm.vmin <= np.log(t) <= norm.vmax]
cb.set_ticks(np.log(ticks), labels=[f"{t:g}" for t in ticks])
cb.set_label("Rate ratio per 1 SD of the exposure", color=ps.TEXT2)
cb.outline.set_visible(False)
fig.suptitle(f"Spatial exposome-wide association study (BYM2), cancer mortality, Brazilian municipalities, "
             f"{years[0]}–{years[1]}", x=0.02, ha="left", fontsize=14, fontweight="bold", color=ps.TEXT)
fig.text(0.02, 0.945, "Poisson model per site × exposure, offset = expected deaths (age and sex), adjusted for "
         "death-certificate indicators, BYM2 spatial random effect on the municipality neighbour graph (R-INLA)\n"
         f"rate ratio per 1 SD (posterior median) · * 95% credible interval excludes 1 and RR ≥ {min_rr:g} or ≤ "
         f"{1 / min_rr:.2f} · φ = spatially structured share of the random effect · numbers as in the exposome "
         "correlation figure", fontsize=9.5, color=ps.TEXT2, va="top")
fig.subplots_adjust(left=0.12, right=0.9, top=0.85, bottom=0.3)
fig.savefig(sm.output.heatmap, dpi=ps.DPI)
plt.close(fig)
# </figure>

# <figure name="exwas_bym2_vs_nb">
doms = list(dict.fromkeys(dom[e] for e in exposures))
colour = dict(zip(doms, ps.PALETTE))
fig, ax = plt.subplots(figsize=(8.5, 8))
x, y = np.log(res["rr_nb"]), np.log(res["rr"])
lim = max(np.abs(x).max(), np.abs(y).max()) * 1.08
for v in (np.log(min_rr), -np.log(min_rr)):
    ax.axvline(v, color=ps.TEXT2, linestyle="--", linewidth=0.7)
    ax.axhline(v, color=ps.TEXT2, linestyle="--", linewidth=0.7)
ax.plot([-lim, lim], [-lim, lim], color=ps.TEXT, linewidth=0.8)
for d_ in doms:
    sel = res["exposure"].map(dom) == d_
    ax.scatter(x[sel], y[sel], s=18, color=colour[d_], label=d_, alpha=0.85, linewidths=0)
ticks = [t for t in [0.6, 0.7, 0.8, 0.9, 1, 1.1, 1.25, 1.5] if abs(np.log(t)) <= lim]
for setter in (ax.set_xticks, ax.set_yticks):
    setter(np.log(ticks), [f"{t:g}" for t in ticks])
ax.set_xlim(-lim, lim)
ax.set_ylim(-lim, lim)
ax.set_aspect("equal")
ax.set_xlabel("Non-spatial ExWAS: NB2 + state fixed effects (RR per SD)", color=ps.TEXT2)
ax.set_ylabel("Spatial ExWAS: Poisson + BYM2 (RR per SD)", color=ps.TEXT2)
ax.legend(frameon=False, fontsize=8.5, loc="upper left")
r = np.corrcoef(x, y)[0, 1]
ps.title(ax, "BYM2 versus non-spatial ExWAS", f"{len(res)} site × exposure pairs · r = {r:.2f} (log RR) · dashed: "
         f"weak-effect limits {1 / min_rr:.2f} and {min_rr:g}")
fig.tight_layout()
fig.savefig(sm.output.scatter, dpi=ps.DPI)
plt.close(fig)
# </figure>
