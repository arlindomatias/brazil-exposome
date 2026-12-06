"""Figures of the sex-stratified comparison (Snakemake script).

- asr_ratio: female / male ratio of the yearly age-standardised rate (Segi), one panel per outcome, Brazil (with 95% CI
  band) and regions; dashed = Brazil ratio of the 60+ truncated ASR;
- exwas: RR per SD in women vs men for every exposure (log scales), rows = approach (change, trend), columns = outcomes;
  colour = exposome year; filled = marked in at least one sex; ringed in red = heterogeneous between sexes (q < alpha),
  labelled.
Reads results/<group>/asr_sex_ratio.tsv and exwas_sex_heterogeneity.tsv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FuncFormatter, MaxNLocator, NullLocator

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, str(Path(sm.input.style).parent))
import plot_style as ps  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()
asr = pd.read_csv(sm.input.asr_ratio, sep="\t")
ex = pd.read_csv(sm.input.exwas, sep="\t")
ex = ex[~ex["baseline"]]
labels = {k: v["label"] for k, v in sm.config["outcomes"]["definitions"].items()}
outcomes = list(labels)
AREAS = {"Brazil": ps.TEXT} | ps.REGION_COLOURS
fmt = FuncFormatter(lambda v, _: f"{v:g}")
TICKS = [0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.1, 1.2, 1.3, 1.5, 1.75, 2, 2.5, 3]


def fixed_log_ticks(axis, lo, hi):
    """Readable ticks on a log axis: the TICKS inside [lo, hi], no minor ticks."""
    ticks = [v for v in TICKS if lo <= v <= hi]
    if len(ticks) > 7:
        ticks = [v for v in ticks if v in (0.3, 0.5, 0.7, 1, 1.5, 2, 3) or (len(ticks) <= 9 and v in (0.8, 1.2))]
    axis.set_major_locator(FixedLocator(ticks))
    axis.set_minor_locator(NullLocator())
    axis.set_major_formatter(fmt)

# <figure name="asr_sex_ratio">
fig, axes = plt.subplots(1, len(outcomes), figsize=(3.6 * len(outcomes), 4.2), sharey=True)
for ax, out in zip(axes, outcomes):
    a = asr[(asr["series"] == out) & (asr["rate"] == "asr")]
    for area, colour in AREAS.items():
        t = a[a["area"] == area].sort_values("year")
        ax.plot(t["year"], t["ratio_female_male"], color=colour, linewidth=2.2 if area == "Brazil" else 1.2,
                alpha=1 if area == "Brazil" else 0.85, zorder=3 + (area == "Brazil"))
        if area == "Brazil":
            ax.fill_between(t["year"], t["lo"], t["hi"], color=colour, alpha=0.12, linewidth=0, zorder=1)
    tr = asr[(asr["series"] == out) & (asr["rate"] == "asr_trunc") & (asr["area"] == "Brazil")].sort_values("year")
    ax.plot(tr["year"], tr["ratio_female_male"], color=ps.TEXT, linewidth=1.2, linestyle="--", zorder=2)
    ax.axhline(1, color=ps.REFERENCE, linewidth=0.9, zorder=1)
    ax.set_yscale("log")
    ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=5))
    ax.tick_params(length=0, labelsize=8)
    ax.set_title(labels[out], fontsize=10, color=ps.TEXT)
ylo, yhi = axes[0].get_ylim()
fixed_log_ticks(axes[0].yaxis, ylo, yhi)
axes[0].set_ylabel("Female / male ASR ratio", fontsize=9)
handles = [Line2D([], [], color=c, linewidth=2.2 if a == "Brazil" else 1.2, label=a) for a, c in AREAS.items()]
handles.append(Line2D([], [], color=ps.TEXT, linewidth=1.2, linestyle="--", label="Brazil, ages 60+"))
fig.legend(handles=handles, loc="upper left", ncol=len(handles), frameon=False, fontsize=9,
           bbox_to_anchor=(0.005, 0.905))
fig.suptitle("Female / male ratio of the age-standardised death rates, 2000–2024", x=0.01, y=0.99, ha="left",
             fontsize=13, fontweight="bold", color=ps.TEXT)
fig.text(0.01, 0.925, "Segi–Doll world standard · log scale · band: 95% CI for Brazil · above 1: women higher",
         fontsize=9, color=ps.TEXT2)
fig.tight_layout(rect=(0, 0, 1, 0.86))
fig.savefig(sm.output.asr_ratio, dpi=ps.DPI)
plt.close(fig)
# </figure>

# <figure name="exwas_sex_comparison">
approaches = list(dict.fromkeys(ex["approach"]))
years = sorted(ex["exposome_year"].unique())
YC = dict(zip(years, [ps.PALETTE[0], ps.PALETTE[1], ps.PALETTE[2]][:len(years)]))
fig, axes = plt.subplots(len(approaches), len(outcomes), figsize=(3.7 * len(outcomes), 3.8 * len(approaches) + 1.0),
                         squeeze=False)
for i, ap in enumerate(approaches):
    for j, out in enumerate(outcomes):
        ax = axes[i, j]
        t = ex[(ex["approach"] == ap) & (ex["outcome"] == out)]
        lo = min(t["rr_male"].min(), t["rr_female"].min()) * 0.97
        hi = max(t["rr_male"].max(), t["rr_female"].max()) * 1.03
        ax.plot([lo, hi], [lo, hi], color=ps.REFERENCE, linewidth=0.9, zorder=1)
        ax.axhline(1, color=ps.GRID, linewidth=0.8, zorder=0)
        ax.axvline(1, color=ps.GRID, linewidth=0.8, zorder=0)
        for yr in years:
            u = t[t["exposome_year"] == yr]
            mk = u["marked_male"] | u["marked_female"]
            ax.scatter(u.loc[mk, "rr_male"], u.loc[mk, "rr_female"], s=18, color=YC[yr], zorder=3, linewidths=0)
            ax.scatter(u.loc[~mk, "rr_male"], u.loc[~mk, "rr_female"], s=18, facecolors="white", edgecolors=YC[yr],
                       linewidths=0.8, zorder=2)
        het = t[t["heterogeneous"]]
        ax.scatter(het["rr_male"], het["rr_female"], s=70, facecolors="none", edgecolors="#c00000", linewidths=1.2,
                   zorder=4)
        for r in het.itertuples():
            ax.annotate(f"{r.label} ({r.exposome_year})", (r.rr_male, r.rr_female), fontsize=6.5, color="#c00000",
                        xytext=(4, -8), textcoords="offset points")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
        for axis in (ax.xaxis, ax.yaxis):
            fixed_log_ticks(axis, lo, hi)
        ax.tick_params(length=0, labelsize=7)
        ax.grid(False)
        ax.set_title(f"{labels[out]}\n{ap}", fontsize=9.5, color=ps.TEXT, loc="left")
        if i == len(approaches) - 1:
            ax.set_xlabel("RR per SD, men", fontsize=8.5)
        if j == 0:
            ax.set_ylabel("RR per SD, women", fontsize=8.5)
handles = [Line2D([], [], marker="o", color=YC[y], linestyle="", markersize=5, label=f"Exposome {y}") for y in years]
handles += [Line2D([], [], marker="o", markerfacecolor="white", markeredgecolor=ps.TEXT2, linestyle="",
                   markersize=5, label="not marked in either sex"),
            Line2D([], [], marker="o", markerfacecolor="none", markeredgecolor="#c00000", linestyle="", markersize=8,
                   label="men ≠ women (BH q < 0.05)")]
fig.legend(handles=handles, loc="upper left", ncol=len(handles), frameon=False, fontsize=9,
           bbox_to_anchor=(0.005, 0.945))
fig.suptitle("Change and trend ExWAS fitted separately in men and women", x=0.01, y=0.995, ha="left", fontsize=13,
             fontweight="bold", color=ps.TEXT)
fig.text(0.01, 0.958, "Each point = one exposure · diagonal = same RR in both sexes · expected deaths from each "
         "sex's national rates", fontsize=9, color=ps.TEXT2)
fig.tight_layout(rect=(0, 0, 1, 0.925))
fig.savefig(sm.output.exwas, dpi=ps.DPI)
plt.close(fig)
# </figure>
