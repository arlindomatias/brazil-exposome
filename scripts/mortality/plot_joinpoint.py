"""Joinpoint regression plots: observed age-standardised rates with the fitted joinpoint trend (one panel
per cancer site, colour = sex), and the AAPC with 95% CI per site x sex.
Snakemake script; reads results/joinpoint_fitted.tsv, joinpoint_segments.tsv and joinpoint_aapc.tsv.
"""
import sys

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.scriptdir)
import plot_style as ps  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()
fit = pd.read_csv(sm.input.fitted, sep="\t")
seg = pd.read_csv(sm.input.segments, sep="\t")
aapc = pd.read_csv(sm.input.aapc, sep="\t")
SEX = {"all": ("Both sexes", ps.TEXT), "male": ("Men", ps.PALETTE[0]), "female": ("Women", ps.PALETTE[1])}
sites = list(dict.fromkeys(fit["site"]))
first, last = fit["year"].min(), fit["year"].max()

# <figure name="joinpoint_trends">
# One panel per site, own y scale (rates differ ~10-fold between sites); points = observed ASR,
# line = fitted joinpoint model, small ticks on the line = joinpoints
ncol = 4
nrow = int(np.ceil(len(sites) / ncol))
fig, axes = plt.subplots(nrow, ncol, figsize=(13, 3.0 * nrow), sharex=True)
for ax, site in zip(axes.flat, sites):
    f = fit[fit["site"] == site]
    for sex, (label, colour) in SEX.items():
        s = f[f["sex"] == sex]
        if s.empty:
            continue
        ax.scatter(s["year"], s["asr"], s=10, color=colour, alpha=0.55, linewidths=0, zorder=2)
        ax.plot(s["year"], s["fitted"], color=colour, linewidth=1.8, zorder=3)
        jp = seg[(seg["site"] == site) & (seg["sex"] == sex)]["start"].iloc[1:]
        ax.scatter(jp, s.set_index("year").loc[jp, "fitted"], s=22, marker="|", color=colour,
                   linewidths=1.6, zorder=4)
    ax.set_title(site, fontsize=10, color=ps.TEXT, loc="left", fontweight="bold")
    lo, hi = f[["asr", "fitted"]].min().min(), f[["asr", "fitted"]].max().max()
    pad = 0.12 * (hi - lo)
    ax.set_ylim(max(lo - pad, 0), hi + pad)
    ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=4))
    ax.yaxis.set_major_locator(MaxNLocator(nbins=4))
    ax.tick_params(length=0, labelsize=8)
for ax in axes.flat[len(sites):]:
    ax.axis("off")
for ax in axes[:, 0]:
    ax.set_ylabel("ASR per 100,000", fontsize=9)
handles = [Line2D([], [], color=c, marker="o", markersize=4, linewidth=1.8, label=l) for l, c in SEX.values()]
axes.flat[-1].legend(handles=handles, frameon=False, loc="center", labelcolor=ps.TEXT,
                     title="Points: observed · line: joinpoint fit", title_fontproperties={"size": 9})
fig.suptitle(f"Joinpoint trends of age-standardised cancer death rates, Brazil, {first}–{last}",
             x=0.01, ha="left", fontsize=14, fontweight="bold", color=ps.TEXT)
fig.text(0.01, 0.935, "Segi–Doll world standard · own y scale per panel (not from zero) · ticks mark joinpoints",
         fontsize=10, color=ps.TEXT2)
fig.tight_layout(rect=(0, 0, 1, 0.925))
fig.savefig(sm.output.trends, dpi=ps.DPI)
plt.close(fig)
# </figure>

# <figure name="joinpoint_aapc">
# Rows ordered by AAPC within site order of the trends figure; colour = sex
a = aapc.copy()
a["label"] = a["site"] + np.where(a["sex"] == "all", "", " · " + a["sex"].map({"male": "men", "female": "women"}))
a = a.iloc[::-1].reset_index(drop=True)
fig, ax = plt.subplots(figsize=(9, 0.32 * len(a) + 1.6))
ax.axvline(0, color=ps.REFERENCE, linewidth=1, zorder=1)
for i, r in a.iterrows():
    colour = SEX[r["sex"]][1]
    ax.plot([r["aapc_lo"], r["aapc_hi"]], [i, i], color=colour, linewidth=2, solid_capstyle="round", zorder=2)
    ax.scatter(r["aapc"], i, s=36, color=colour, zorder=3, edgecolors="white", linewidths=0.8)
    ax.text(max(a["aapc_hi"].max(), 0) + 0.35, i, f"{r['aapc']:+.2f}%", va="center", fontsize=8.5,
            color=ps.TEXT2)
ax.set_yticks(range(len(a)), a["label"], fontsize=9)
ax.set_ylim(-0.7, len(a) - 0.3)
ax.set_xlabel(f"Average annual percent change (AAPC) {first}–{last}, 95% CI")
ax.grid(axis="y", visible=False)
ax.tick_params(length=0)
ps.title(ax, "Average annual change in age-standardised cancer death rates, Brazil",
         "Joinpoint regression on yearly rates · colour = sex (black: both sexes) · negative = falling")
fig.tight_layout()
fig.savefig(sm.output.aapc, dpi=ps.DPI)
plt.close(fig)
# </figure>

# <figure name="joinpoint_sensitivity">
# AAPC over the common window in each scenario (colour = scenario), one row per series, with 95% CI
sens = pd.read_csv(sm.input.sensitivity, sep="\t")
SCEN = {"main": ("Main model", ps.TEXT), "pre_covid": ("Fitted to pre-COVID years only", ps.PALETTE[0]),
        "covid_excluded": ("COVID years left out", ps.PALETTE[1]), "main_max2": ("At most 2 joinpoints", ps.PALETTE[2])}
win = sens["window"].iloc[0].replace("-", "–")
sens["label"] = sens["site"] + np.where(sens["sex"] == "all", "",
                                        " · " + sens["sex"].map({"male": "men", "female": "women"}))
rows = list(dict.fromkeys(sens["label"]))[::-1]
fig, ax = plt.subplots(figsize=(9, 0.42 * len(rows) + 1.6))
ax.axvline(0, color=ps.REFERENCE, linewidth=1, zorder=1)
offs = dict(zip(SCEN, np.linspace(0.27, -0.27, len(SCEN))))
for name, (label, colour) in SCEN.items():
    s = sens[sens["scenario"] == name].set_index("label").loc[rows]
    yy = np.arange(len(rows)) + offs[name]
    ax.hlines(yy, s["aapc_window_lo"], s["aapc_window_hi"], color=colour, linewidth=1.4, zorder=2)
    ax.scatter(s["aapc_window"], yy, s=18, color=colour, zorder=3, label=label)
for k in range(1, len(rows)):
    ax.axhline(k - 0.5, color=ps.GRID, linewidth=0.8, zorder=0)
ax.set_yticks(range(len(rows)), rows, fontsize=9)
ax.set_ylim(-0.6, len(rows) - 0.4)
ax.grid(axis="y", visible=False)
ax.set_xlabel(f"AAPC {win} (%), 95% CI")
ax.tick_params(length=0)
ax.legend(frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1), labelcolor=ps.TEXT, fontsize=9)
ps.title(ax, f"Joinpoint sensitivity: AAPC {win} under four model choices",
         "Same window in every scenario · age-standardised rates, Brazil")
fig.tight_layout()
fig.savefig(sm.output.sensitivity, dpi=ps.DPI)
plt.close(fig)
# </figure>
