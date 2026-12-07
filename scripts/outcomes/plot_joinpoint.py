"""Joinpoint figures of the outcome age-standardised rates (Snakemake script).

- trends: one row per series (outcomes, then reference series), one column per sex; points = observed ASR, lines =
  joinpoint fit, colour = area (Brazil black, regions in their fixed colours), log y scale shared along each row
  (regional levels differ several-fold), small ticks on the lines = joinpoints;
- aapc: AAPC over the whole period with 95% CI, one panel per series, rows = areas, colour = sex.
Reads results/<group>/joinpoint_fitted.tsv, joinpoint_segments.tsv and joinpoint_aapc.tsv (admissions_joinpoint_* for
the SUS admissions, params.source; same code blocks).
"""
import sys
import textwrap

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, LogLocator, MaxNLocator, NullFormatter

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, str(__import__("pathlib").Path(sm.input.style).parent))
import plot_style as ps  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
sys.path.insert(0, sm.scriptdir)
import source as osrc  # noqa: E402

ps.apply()
ocfg = osrc.load(sm)   # deaths, or SUS admissions (params.source)
T = ocfg["text"]
fit = osrc.read(sm.input.fitted, ocfg)
seg = osrc.read(sm.input.segments, ocfg)
aapc = osrc.read(sm.input.aapc, ocfg)
if aapc["skipped"].notna().any():
    print("skipped series:\n" + aapc[aapc["skipped"].notna()].to_string(), file=sys.stderr)
aapc = aapc[aapc["skipped"].isna()]
AREAS = {"Brazil": ps.TEXT} | ps.REGION_COLOURS
SEX = {"all": ("Both sexes", ps.TEXT), "male": ("Men", ps.PALETTE[0]), "female": ("Women", ps.PALETTE[1])}
series = list(dict.fromkeys(fit["series"]))
labels = fit.drop_duplicates("series").set_index("series")["label"]
first, last = fit["year"].min(), fit["year"].max()

# <figure name="asr_joinpoint">
fig, axes = plt.subplots(len(series), 3, figsize=(12, 2.7 * len(series) + 1.2), sharex=True, sharey="row")
for i, s_name in enumerate(series):
    f = fit[fit["series"] == s_name]
    for j, (sex, (sex_label, _)) in enumerate(SEX.items()):
        ax = axes[i, j]
        for area, colour in AREAS.items():
            s = f[(f["area"] == area) & (f["sex"] == sex)]
            if s.empty:
                continue
            lw = 2.2 if area == "Brazil" else 1.5
            ax.scatter(s["year"], s["rate"], s=7, color=colour, alpha=0.5, linewidths=0, zorder=2)
            ax.plot(s["year"], s["fitted"], color=colour, linewidth=lw, zorder=3 + (area == "Brazil"))
            jp = seg[(seg["series"] == s_name) & (seg["area"] == area) & (seg["sex"] == sex)]["start"].iloc[1:]
            ax.scatter(jp, s.set_index("year").loc[jp, "fitted"], s=26, marker="|", color=colour, linewidths=1.5,
                       zorder=5)
        ax.set_yscale("log")
        ax.yaxis.set_major_locator(LogLocator(base=10, subs=(1, 2, 5)))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
        ax.yaxis.set_minor_formatter(NullFormatter())
        ax.grid(True, which="major", axis="y")
        ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=5))
        ax.tick_params(length=0, labelsize=8)
        ax.set_title(sex_label, fontsize=9, color=ps.TEXT2, loc="left", fontweight="normal", pad=4)
        if j == 0:
            ax.set_ylabel("ASR per 100,000", fontsize=8.5)
            # out of the layout: a long outcome label would otherwise widen the first column (wide gaps between the
            # panels); its height is reserved by h_pad in tight_layout below
            ax.text(0, 1.16, labels[s_name], transform=ax.transAxes, fontsize=10.5, fontweight="bold",
                    color=ps.TEXT, va="bottom").set_in_layout(False)
handles = [Line2D([], [], color=c, marker="o", markersize=4, linewidth=2, label=a) for a, c in AREAS.items()]
H = fig.get_figheight()   # header placed in inches from the top (figure fractions left large gaps on a tall figure)
fig.legend(handles=handles, loc="upper left", ncol=6, frameon=False, fontsize=9,
           bbox_to_anchor=(0.005, 1 - 0.62 / H))
fig.suptitle(f"Age-standardised {T['rate']}s ({T['system']}) and joinpoint trends, Brazil and regions, {first}–{last}",
             x=0.01, y=1 - 0.12 / H, ha="left", va="top", fontsize=13, fontweight="bold", color=ps.TEXT)
fig.text(0.01, 1 - 0.52 / H, "Segi–Doll world standard · points: observed, lines: joinpoint fit, ticks: joinpoints · "
         "log scale shared along each row", fontsize=9, color=ps.TEXT2)
fig.tight_layout(rect=(0, 0, 1, 1 - 1.35 / H), h_pad=3.6, w_pad=1.2)
fig.savefig(sm.output.trends, dpi=ps.DPI)
plt.close(fig)
# </figure>

# <figure name="joinpoint_aapc">
ncol = 3
nrow = int(np.ceil(len(series) / ncol))
fig, axes = plt.subplots(nrow, ncol, figsize=(12, 3.3 * nrow + 1.0), sharey=True)
areas = list(AREAS)
offset = {"all": -0.22, "male": 0.0, "female": 0.22}
for ax, s_name in zip(axes.flat, series):
    a = aapc[aapc["series"] == s_name]
    ax.axvline(0, color=ps.REFERENCE, linewidth=1, zorder=1)
    for _, r in a.iterrows():
        y = areas.index(r["area"]) + offset[r["sex"]]
        colour = SEX[r["sex"]][1]
        ax.plot([r["aapc_lo"], r["aapc_hi"]], [y, y], color=colour, linewidth=1.8, solid_capstyle="round", zorder=2)
        ax.scatter(r["aapc"], y, s=26, color=colour, zorder=3, edgecolors="white", linewidths=0.6)
    ax.set_yticks(range(len(areas)), areas, fontsize=9)
    ax.set_ylim(len(areas) - 0.5, -0.5)
    ax.grid(True, axis="x")
    ax.grid(False, axis="y")
    ax.tick_params(length=0, labelsize=8.5)
    ax.set_title(textwrap.fill(labels[s_name], 44), fontsize=10, color=ps.TEXT)
    ax.set_xlabel(f"AAPC {first}–{last} (%)", fontsize=8.5)
    lo, hi = min(a["aapc_lo"].min(), 0), max(a["aapc_hi"].max(), 0)
    ax.set_xlim(lo - 0.08 * (hi - lo), hi + 0.08 * (hi - lo))
for ax in axes.flat[len(series):]:
    ax.axis("off")
handles = [Line2D([], [], color=c, marker="o", markersize=5, linewidth=1.8, label=l) for l, c in SEX.values()]
fig.legend(handles=handles, loc="upper right", ncol=3, frameon=False, fontsize=9, bbox_to_anchor=(0.99, 0.975))
fig.suptitle(f"Average annual percent change of the age-standardised {T['rate']}s ({T['system']}), {first}–{last}",
             x=0.01, ha="left", fontsize=13, fontweight="bold", color=ps.TEXT)
fig.text(0.01, 0.94, "Joinpoint regression (BIC selection) · 95% confidence intervals · own x scale per panel",
         fontsize=9, color=ps.TEXT2)
fig.tight_layout(rect=(0, 0, 1, 0.93))
fig.savefig(sm.output.aapc, dpi=ps.DPI)
plt.close(fig)
# </figure>
