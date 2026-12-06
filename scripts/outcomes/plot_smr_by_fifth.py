"""Figures of the SMR by socioeconomic fifths (Snakemake script).

- brazil: rows = outcomes + the % of ill-defined deaths, columns = variables; x = national population-weighted fifth
  (1 = lowest value), y = SMR (log scale, 95% CI), one line per period (light to dark = earlier to later);
- regions: ratio of the SMR of the highest to the lowest fifth (95% CI, log scale), Brazil and within each region,
  one marker per period; panels = outcome x variable.
Reads results/<group>/smr_by_fifth.tsv and smr_fifth_summary.tsv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, str(Path(sm.input.style).parent))
import plot_style as ps  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
sys.path.insert(0, sm.scriptdir)
import source as osrc  # noqa: E402

ps.apply()
ocfg = osrc.load(sm)   # deaths, or SUS admissions (params.source; SAR, all-cause O/E row)
T = ocfg["text"]
R = T["ratio"]
g = osrc.read(sm.input.groups, ocfg)
s = osrc.read(sm.input.summary, ocfg)
labels = {k: v["label"] for k, v in ocfg["definitions"].items()}
VAR_LABELS = {"income_per_capita": "Income per capita", "illiteracy": "Illiteracy (15+)"}
outcomes = list(dict.fromkeys(g["outcome"]))
variables = list(dict.fromkeys(g["variable"]))
periods = list(dict.fromkeys(g["period"]))
census = g.drop_duplicates("period").set_index("period")["census_year"]
BLUES = ["#9ecae1", "#4292c6", "#08306b"][-len(periods):] if len(periods) <= 3 else plt.cm.Blues(
    np.linspace(0.35, 0.95, len(periods)))
COL = dict(zip(periods, BLUES))
k = int(g["group"].max())
fmt = FuncFormatter(lambda v, _: f"{v:g}")


def log_axis(ax, axis="y"):
    a = ax.yaxis if axis == "y" else ax.xaxis
    (ax.set_yscale if axis == "y" else ax.set_xscale)("log")
    a.set_major_locator(LogLocator(base=10, subs=(1, 2, 5)))
    a.set_major_formatter(fmt)
    a.set_minor_formatter(NullFormatter())


def var_label(v):
    return VAR_LABELS.get(v, v.replace("_", " ").capitalize())


# <figure name="smr_by_fifth">
b = g[g["area"] == "Brazil"]
fig, axes = plt.subplots(len(outcomes) + 1, len(variables), figsize=(4.6 * len(variables) + 1.2,
                         2.6 * (len(outcomes) + 1) + 1.3), sharex=True, squeeze=False)
for j, var in enumerate(variables):
    for i, out in enumerate(outcomes):
        ax = axes[i, j]
        for n, per in enumerate(periods):
            t = b[(b["variable"] == var) & (b["outcome"] == out) & (b["period"] == per)].sort_values("group")
            x = t["group"] + (n - (len(periods) - 1) / 2) * 0.08
            ax.errorbar(x, t["smr"], yerr=[t["smr"] - t["smr_lo"], t["smr_hi"] - t["smr"]], color=COL[per],
                        linewidth=1.8, marker="o", markersize=4, capsize=0, elinewidth=1)
        ax.axhline(1, color=ps.REFERENCE, linewidth=0.9, zorder=1)
        log_axis(ax)
        ax.set_title(labels[out] if j == 0 else "", fontsize=10, color=ps.TEXT, loc="left")
        if j == 0:
            ax.set_ylabel(f"{R} (Brazil = 1)", fontsize=8.5)
    ax = axes[-1, j]
    for per in periods:
        t = b[(b["variable"] == var) & (b["outcome"] == outcomes[0]) & (b["period"] == per)].sort_values("group")
        ax.plot(t["group"], t["ill_defined_pct"], color=COL[per], linewidth=1.8, marker="o", markersize=4)
    ax.set_ylim(0, None)
    ax.set_title(("Ill-defined causes (R00–R99), % of all deaths" if ocfg["source"] == "deaths" else
                  "All SUS admissions, observed / expected (%): access to SUS hospitals") if j == 0 else "",
                 fontsize=10, color=ps.TEXT, loc="left")
    if j == 0:
        ax.set_ylabel("% of deaths" if ocfg["source"] == "deaths" else "O/E (%)", fontsize=8.5)
    ax.set_xticks(range(1, k + 1), ["1\nlowest"] + [str(i) for i in range(2, k)] + [f"{k}\nhighest"], fontsize=8)
    ax.set_xlabel(f"{var_label(var)}, population-weighted fifth", fontsize=9)
    axes[0, j].text(0.5, 1.22, var_label(var), transform=axes[0, j].transAxes, ha="center", fontsize=11,
                    fontweight="bold", color=ps.TEXT)
for ax in axes.flat:
    ax.tick_params(length=0, labelsize=8)
handles = [Line2D([], [], color=COL[p], marker="o", markersize=4, linewidth=1.8,
                  label=f"{p} (fifths of {census[p]})") for p in periods]
fig.legend(handles=handles, loc="upper left", ncol=len(periods), frameon=False, fontsize=9,
           bbox_to_anchor=(0.005, 0.962))
fig.suptitle(f"Outcome {R} ({T['system']}) by socioeconomic fifth of the municipality of residence, Brazil", x=0.01, y=0.997,
             ha="left", fontsize=13, fontweight="bold", color=ps.TEXT)
fig.text(0.01, 0.976, f"Fifths of the census year before the period, each ~20% of the population · expected {T['unit']} "
         "from national sex × age rates of the period · 95% exact CI", fontsize=9, color=ps.TEXT2)
fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig(sm.output.brazil, dpi=ps.DPI)
plt.close(fig)
# </figure>

# <figure name="smr_fifth_ratio_regions">
areas = ["Brazil"] + list(ps.REGION_COLOURS)
fig, axes = plt.subplots(len(outcomes), len(variables), figsize=(4.8 * len(variables) + 1.0, 2.5 * len(outcomes) + 1.2),
                         sharey=True, squeeze=False)
for i, out in enumerate(outcomes):
    for j, var in enumerate(variables):
        ax = axes[i, j]
        t = s[(s["outcome"] == out) & (s["variable"] == var)]
        for n, per in enumerate(periods):
            u = t[t["period"] == per].set_index("area").reindex(areas)
            y = np.arange(len(areas)) + (n - (len(periods) - 1) / 2) * 0.22
            ax.errorbar(u["ratio_top_bottom"], y, xerr=[u["ratio_top_bottom"] - u["ratio_lo"],
                                                         u["ratio_hi"] - u["ratio_top_bottom"]],
                        fmt="o", color=COL[per], markersize=4, elinewidth=1.4, capsize=0)
        ax.axvline(1, color=ps.REFERENCE, linewidth=0.9, zorder=1)
        log_axis(ax, "x")
        ax.set_yticks(range(len(areas)), areas, fontsize=8.5)
        ax.set_ylim(len(areas) - 0.5, -0.5)
        ax.grid(True, axis="x", which="major")
        ax.grid(False, axis="y")
        ax.tick_params(length=0, labelsize=8)
        ax.set_title(f"{labels[out]} · {var_label(var).lower()}", fontsize=9.5, color=ps.TEXT, loc="left")
        if i == len(outcomes) - 1:
            ax.set_xlabel(f"{R} ratio, highest / lowest fifth", fontsize=8.5)
handles = [Line2D([], [], color=COL[p], marker="o", markersize=4, linewidth=1.4, label=p) for p in periods]
fig.legend(handles=handles, loc="upper left", ncol=len(periods), frameon=False, fontsize=9,
           bbox_to_anchor=(0.005, 0.955))
fig.suptitle(f"{R} ratio ({T['system']}) between the highest and the lowest socioeconomic fifth, Brazil and within "
             "regions", x=0.01,
             y=0.997, ha="left", fontsize=12.5, fontweight="bold", color=ps.TEXT)
fig.text(0.01, 0.972, "Regional rows use fifths of the region's own municipalities · log scale · 95% CI",
         fontsize=9, color=ps.TEXT2)
fig.tight_layout(rect=(0, 0, 1, 0.94))
fig.savefig(sm.output.regions, dpi=ps.DPI)
plt.close(fig)
# </figure>
