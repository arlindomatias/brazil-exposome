"""STL decomposition plots (Snakemake script): the three components of cancer deaths per day, and the
seasonal effect of each month for cancer-related deaths per day (underlying cause cancer), deaths with cancer
itself as the immediate cause per day (from results/immediate_cause_seasonal.tsv, same STL settings,
years of the immediate-cause analysis) and deaths of all causes per day.
Reads results/stl_monthly.tsv, results/stl_seasonal_by_month.tsv and results/immediate_cause_seasonal.tsv.
"""
import sys

import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.scriptdir)
import plot_style as ps  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()
comp = pd.read_csv(sm.input.components, sep="\t")
bym = pd.read_csv(sm.input.by_month, sep="\t")
c = comp[comp["series"] == "deaths_per_day"].copy()
c["t"] = c["year"] + (c["month"] - 0.5) / 12
first, last = int(c["year"].min()), int(c["year"].max())

# <figure name="stl_decomposition">
# Three stacked panels sharing the time axis: data + trend, seasonal effect (%), remainder (%)
fig, axes = plt.subplots(3, 1, figsize=(11, 8.2), sharex=True, gridspec_kw={"height_ratios": [2.2, 1, 1]})
ax = axes[0]
ax.plot(c["t"], c["observed"], color=ps.PALETTE[0], linewidth=1, alpha=0.55, label="Deaths per day")
ax.plot(c["t"], c["trend"], color=ps.TEXT, linewidth=2.2, label="Trend")
ax.set_ylim(0, c["observed"].max() * 1.1)
ax.yaxis.set_major_formatter(ps.THOUSANDS)
ax.set_ylabel("Deaths per day")
ax.legend(frameon=False, loc="upper left", labelcolor=ps.TEXT)
ps.title(ax, f"STL decomposition of cancer deaths per day, Brazil, {first}–{last}",
         "Monthly deaths ÷ days in the month · multiplicative (STL on the log), robust · seasonal and remainder "
         "as % of the trend")

ax = axes[1]
ax.axhline(0, color=ps.REFERENCE, linewidth=0.8)
ax.plot(c["t"], c["seasonal_pct"], color=ps.PALETTE[0], linewidth=1.2)
ax.set_ylabel("Season (%)")

ax = axes[2]
ax.axhline(0, color=ps.REFERENCE, linewidth=0.8)
ax.vlines(c["t"], 0, c["remainder_pct"], color=ps.TEXT2, linewidth=1.1)
low = c[c["robust_weight"] < 0.5]
ax.scatter(low["t"], low["remainder_pct"], s=14, color=ps.PALETTE[7], zorder=3,
           label="Down-weighted by the robust fit (weight < 0.5)")
ax.set_ylabel("Remainder (%)")
ax.legend(frameon=False, loc="lower left", labelcolor=ps.TEXT, fontsize=9)
ax.set_xlabel("Month of death")
ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=12))
for a in axes:
    a.set_xlim(first, last + 1)
    a.tick_params(length=0)
fig.tight_layout()
fig.savefig(sm.output.decomposition, dpi=ps.DPI)
plt.close(fig)
# </figure>

# <figure name="stl_seasonal_by_month">
# Mean seasonal effect per month (line), min-max across years (band); colour = series
# Cancer as the immediate cause: the immediate-cause group whose name starts with "Cancer itself"
ic = pd.read_csv(sm.input.immediate, sep="\t")
ic_group = [g for g in ic["group"].unique() if g.startswith("Cancer itself")]
if len(ic_group) != 1:
    raise ValueError(f"Expected one 'Cancer itself' immediate-cause group, found {ic_group}")
ic_first = sm.config["immediate_cause"]["first_year"]
bym = pd.concat([bym, ic[ic["group"] == ic_group[0]].assign(series="cancer_immediate_per_day")])
SERIES = {"deaths_per_day": ("Cancer-related deaths per day", ps.PALETTE[0]),
          "cancer_immediate_per_day": (f"Cancer as immediate cause, per day ({ic_first}–{last})", ps.PALETTE[2]),
          "all_deaths_per_day": ("Deaths of all causes per day", ps.PALETTE[1])}
fig, ax = plt.subplots(figsize=(11, 5))
ax.axhline(0, color=ps.REFERENCE, linewidth=1)
for series, (label, colour) in SERIES.items():
    b = bym[bym["series"] == series]
    ax.fill_between(b["month"], b["seasonal_pct_min"], b["seasonal_pct_max"], color=colour, alpha=0.15, linewidth=0)
    ax.plot(b["month"], b["seasonal_pct_mean"], color=colour, linewidth=2.2, marker="o", markersize=4)
ax.set_xticks(range(1, 13), ps.MONTHS)
ax.set_xlim(0.7, 12.3)
ax.set_ylabel("Seasonal effect (% of trend)")
ax.tick_params(length=0)
handles = [Line2D([], [], color=col, linewidth=2.2, marker="o", markersize=4, label=l) for l, col in SERIES.values()]
handles.append(Patch(color=ps.TEXT2, alpha=0.2, label="Range across years"))
ax.legend(handles=handles, frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1), labelcolor=ps.TEXT)
ps.title(ax, "Seasonal effect of each month on deaths per day, Brazil",
         "STL seasonal component · line: mean over years · above 0 = more deaths than the trend · "
         "per day, so month length plays no role")
fig.tight_layout()
fig.savefig(sm.output.seasonal, dpi=ps.DPI)
plt.close(fig)
# </figure>
