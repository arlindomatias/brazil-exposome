"""BKMR figures (Snakemake script): overall mixture effect + inclusion probabilities, single-exposure effects,
exposure-response curves.

Inputs: results/bkmr_{overall,pips,singvar,univar,info}.tsv; results/exposome_variables.tsv (labels, numbers as in
the exposome correlation figures). h() is on the log SMR scale; figures show exp(h differences) = ratio of SMRs.
- bkmr_overall_pip.png: left, ratio of SMRs when every exposure is at quantile q versus all at the median (95%
  credible band), one line per site (site palette order of config `bkmr.sites`); right, marginal posterior
  inclusion probability of each exposure (group PIP x conditional PIP) per site, sequential blue ramp.
- bkmr_single_variable.png: one panel per site, ratio of SMRs for one exposure moving from P25 to P75 with the
  others fixed at P25, P50 or P75 (different markers; if they differ, the exposure interacts with the rest).
- bkmr_univariate.png: exposure-response curves (others at the median) of the `n_top` exposures with the
  highest marginal PIP per site; x = oriented z-score (SD towards deprivation).
"""
import os
import sys

import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "mortality"))
import plot_style as ps  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()
overall = pd.read_csv(sm.input.overall, sep="\t")
pips = pd.read_csv(sm.input.pips, sep="\t")
singvar = pd.read_csv(sm.input.singvar, sep="\t")
univar = pd.read_csv(sm.input.univar, sep="\t")
info = pd.read_csv(sm.input.info, sep="\t").set_index("site")
var = pd.read_csv(sm.input.variables, sep="\t")
sites = list(sm.config["bkmr"]["sites"])
num = {v: i + 1 for i, v in enumerate(var["variable"])}
lab = dict(zip(var["variable"], var["label"]))
rev = set(sm.config["mixture"]["reverse"])
name = lambda v: f"{num[v]}. {lab[v].split(' (')[0]}" + (" (rev.)" if v in rev else "")
pips["pip"] = pips["groupPIP"] * pips["condPIP"]
mix = [v for v in var["variable"] if v in set(pips["variable"])]
COL = dict(zip(sites, ps.PALETTE))
years = sm.config["exwas"]["years"]
n_top = 3
TICKS = [0.25, 0.33, 0.5, 0.67, 0.8, 0.9, 1, 1.1, 1.25, 1.5, 2, 3, 4]


def log_ticks(axis, lo, hi):
    """Readable ticks on a log axis: the values of TICKS inside [lo, hi] (at least 1)."""
    t = [v for v in TICKS if lo * 0.98 <= v <= hi * 1.02] or [1]
    axis.set_ticks(t, [f"{v:g}" for v in t])
    axis.set_minor_locator(plt.NullLocator())

# <figure name="bkmr_overall_pip">
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 8.5), gridspec_kw={"width_ratios": [1, 1.25], "wspace": 0.35})
ax1.axhline(1, color=ps.TEXT, linewidth=0.8)
for s in sites:
    o = overall[overall["site"] == s]
    ax1.fill_between(o["quantile"], np.exp(o["est"] - 1.96 * o["sd"]), np.exp(o["est"] + 1.96 * o["sd"]),
                     color=COL[s], alpha=0.15, linewidth=0)
    ax1.plot(o["quantile"], np.exp(o["est"]), color=COL[s], linewidth=2, label=s)
ax1.set_yscale("log")
ticks = [0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.1, 1.25, 1.5, 2]
lo, hi = ax1.get_ylim()
ax1.set_yticks([t for t in ticks if lo <= t <= hi], [f"{t:g}" for t in ticks if lo <= t <= hi])
ax1.minorticks_off()
ax1.set_xlabel("Quantile of every exposure (oriented: higher = more deprived)", color=ps.TEXT2)
ax1.set_ylabel("Ratio of SMRs vs all exposures at the median (95% CrI)", color=ps.TEXT2)
ax1.set_title("Overall mixture effect", loc="left", fontsize=11, color=ps.TEXT)
ax1.legend(frameon=False, fontsize=9, loc="best")
P = pips.pivot(index="site", columns="variable", values="pip").reindex(index=sites, columns=mix)
cmap = LinearSegmentedColormap.from_list("seq", ["#ffffff", "#9ecae1", "#2171b5", "#08306b"])
im = ax2.imshow(P.to_numpy().T, cmap=cmap, vmin=0, vmax=1, aspect="auto")
for i in range(len(mix)):
    for j in range(len(sites)):
        v = P.iat[j, i]
        ax2.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=8, color="white" if v > 0.6 else ps.TEXT)
ax2.set_xticks(range(len(sites)), sites, rotation=30, ha="right", rotation_mode="anchor", fontsize=9)
ax2.set_yticks(range(len(mix)), [name(v) for v in mix], fontsize=8.5)
ax2.tick_params(length=0)
ax2.grid(False)
for sp in ax2.spines.values():
    sp.set_visible(False)
cb = fig.colorbar(im, ax=ax2, fraction=0.04, pad=0.02, shrink=0.6)
cb.set_label("Posterior inclusion probability", color=ps.TEXT2)
cb.outline.set_visible(False)
ax2.set_title("Which exposures enter h(): group PIP × conditional PIP", loc="left", fontsize=11, color=ps.TEXT)
fig.suptitle(f"Bayesian kernel machine regression of cancer mortality on the deprivation mixture, {years[0]}–{years[1]}",
             x=0.02, ha="left", fontsize=14, fontweight="bold", color=ps.TEXT)
fig.text(0.02, 0.935, f"Outcome log SMR per municipality (expected deaths ≥ {sm.config['bkmr']['min_expected']}: "
         f"{int(info['n'].min()):,}–{int(info['n'].max()):,} municipalities) · {len(mix)} exposures, domains as groups "
         "· linear adjustment for state, climate and death-certificate indicators · (rev.) = reversed",
         fontsize=9.5, color=ps.TEXT2)
fig.subplots_adjust(left=0.06, right=0.97, top=0.86, bottom=0.17)
fig.savefig(sm.output.overall, dpi=ps.DPI)
plt.close(fig)
# </figure>

# <figure name="bkmr_single_variable">
MARK = {0.25: ("o", "others at P25"), 0.5: ("s", "others at P50"), 0.75: ("^", "others at P75")}
fig, axes = plt.subplots(1, len(sites), figsize=(17, 7.5), sharey=True)
yy = np.arange(len(mix))
for ax, s in zip(axes, sites):
    d = singvar[singvar["site"] == s]
    ax.axvline(1, color=ps.TEXT, linewidth=0.8)
    for k, (qf, (mk, lb)) in enumerate(MARK.items()):
        g = d[np.isclose(d["q.fixed"], qf)].set_index("variable").reindex(mix)
        off = (k - 1) * 0.22
        ax.hlines(yy + off, np.exp(g["est"] - 1.96 * g["sd"]), np.exp(g["est"] + 1.96 * g["sd"]), color=COL[s],
                  linewidth=1, alpha=0.7)
        ax.plot(np.exp(g["est"]), yy + off, mk, color=COL[s], markersize=4.5, label=lb,
                markerfacecolor="white" if qf != 0.5 else COL[s])
    ax.set_xscale("log")
    log_ticks(ax.xaxis, *ax.get_xlim())
    ax.set_title(s, fontsize=10, color=ps.TEXT, loc="left")
    ax.set_xlabel("Ratio of SMRs, P25 → P75", color=ps.TEXT2, fontsize=8.5)
    ax.tick_params(axis="x", labelsize=8)
axes[0].set_yticks(yy, [name(v) for v in mix], fontsize=8.5)
axes[0].set_ylim(len(mix) - 0.5, -0.5)
axes[0].legend(frameon=False, fontsize=8, loc="lower left", bbox_to_anchor=(0, -0.3), ncol=3)
fig.suptitle("BKMR: effect of each exposure from its 25th to its 75th percentile, the others fixed",
             x=0.02, ha="left", fontsize=14, fontweight="bold", color=ps.TEXT)
fig.text(0.02, 0.93, "95% credible intervals · markers differing between the three fixed levels = interaction with the "
         "rest of the mixture · log x axis", fontsize=9.5, color=ps.TEXT2)
fig.subplots_adjust(left=0.17, right=0.98, top=0.86, bottom=0.17, wspace=0.12)
fig.savefig(sm.output.single, dpi=ps.DPI)
plt.close(fig)
# </figure>

# <figure name="bkmr_univariate">
fig, axes = plt.subplots(len(sites), n_top, figsize=(13, 3 * len(sites)), sharey="row")
for r_, s in enumerate(sites):
    top = pips[pips["site"] == s].nlargest(n_top, "pip")
    for c_, (v, pip) in enumerate(top[["variable", "pip"]].itertuples(index=False)):
        ax = axes[r_, c_]
        u = univar[(univar["site"] == s) & (univar["variable"] == v)]
        ax.axhline(1, color=ps.TEXT, linewidth=0.8)
        ax.fill_between(u["z"], np.exp(u["est"] - 1.96 * u["se"]), np.exp(u["est"] + 1.96 * u["se"]),
                        color=COL[s], alpha=0.2, linewidth=0)
        ax.plot(u["z"], np.exp(u["est"]), color=COL[s], linewidth=2)
        ax.set_yscale("log")
        ax.set_title(f"{name(v)} (PIP {pip:.2f})", fontsize=9, color=ps.TEXT, loc="left")
        if c_ == 0:
            ax.set_ylabel(f"{s}\nratio of SMRs", color=ps.TEXT2, fontsize=9)
        if r_ == len(sites) - 1:
            ax.set_xlabel("Exposure, SD towards deprivation", color=ps.TEXT2, fontsize=9)
        ax.tick_params(labelsize=8)
for row in axes:
    lo = min(a.get_ylim()[0] for a in row); hi = max(a.get_ylim()[1] for a in row)
    for a in row:
        a.set_ylim(lo, hi)
        log_ticks(a.yaxis, lo, hi)
fig.suptitle(f"BKMR: exposure-response curves of the {n_top} exposures with the highest inclusion probability",
             x=0.02, y=0.995, ha="left", fontsize=14, fontweight="bold", color=ps.TEXT)
fig.text(0.02, 0.968, "Other exposures at their median · 95% credible band · ratio of SMRs relative to the "
         "exposure's own mean (h centred)", fontsize=9.5, color=ps.TEXT2)
fig.subplots_adjust(left=0.1, right=0.98, top=0.93, bottom=0.05, hspace=0.55, wspace=0.12)
fig.savefig(sm.output.univariate, dpi=ps.DPI)
plt.close(fig)
# </figure>
