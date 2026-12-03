"""STL decomposition plots (Snakemake script): the three components of the monthly death count, and the
seasonal effect of each month for cancer deaths per day and deaths of all causes per day.
Reads results/stl_monthly.tsv and results/stl_seasonal_by_month.tsv.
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
c = comp[comp["series"] == "deaths"].copy()
c["t"] = c["year"] + (c["month"] - 0.5) / 12
first, last = int(c["year"].min()), int(c["year"].max())

# <figure name="stl_decomposition">
# Three stacked panels sharing the time axis: data + trend, seasonal effect (%), remainder (%)
fig, axes = plt.subplots(3, 1, figsize=(11, 8.2), sharex=True, gridspec_kw={"height_ratios": [2.2, 1, 1]})
ax = axes[0]
ax.plot(c["t"], c["observed"], color=ps.PALETTE[0], linewidth=1, alpha=0.55, label="Deaths per month")
ax.plot(c["t"], c["trend"], color=ps.TEXT, linewidth=2.2, label="Trend")
ax.set_ylim(0, c["observed"].max() * 1.1)
ax.yaxis.set_major_formatter(ps.THOUSANDS)
ax.set_ylabel("Deaths")
ax.legend(frameon=False, loc="upper left", labelcolor=ps.TEXT)
ps.title(ax, f"STL decomposition of monthly cancer deaths, Brazil, {first}–{last}",
         "Multiplicative (STL on log counts), robust · seasonal and remainder as % of the trend")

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
fig.savefig(sm.output.decomposition, dpi=200)
plt.close(fig)
# </figure>

# <figure name="stl_seasonal_by_month">
# Mean seasonal effect per month (line), min-max across years (band); colour = series
SERIES = {"deaths_per_day": ("Cancer deaths per day", ps.PALETTE[0]),
          "all_deaths_per_day": ("Deaths of all causes per day", ps.PALETTE[1])}
fig, ax = plt.subplots(figsize=(10, 5))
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
handles.append(Patch(color=ps.TEXT2, alpha=0.2, label=f"Range across years ({first}–{last})"))
ax.legend(handles=handles, frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1), labelcolor=ps.TEXT)
ps.title(ax, "Seasonal effect of each month on deaths per day, Brazil",
         "STL seasonal component · line: mean over years · above 0 = more deaths than the trend · "
         "per day, so month length plays no role")
fig.tight_layout()
fig.savefig(sm.output.seasonal, dpi=200)
plt.close(fig)
# </figure>

# <figure name="stl_residual_acf">
# ACF (top) and PACF (bottom) of the STL remainder of deaths per day; columns = period; grey band =
# approximate 95% limits for white noise (+/- 1.96 / sqrt(n))
acf_t = pd.read_csv(sm.input.acf, sep="\t")
a = acf_t[acf_t["series"] == "deaths_per_day"]
periods = list(dict.fromkeys(a["period"]))
fig, axes = plt.subplots(2, len(periods), figsize=(11, 6), sharex=True, sharey=True)
for j, period in enumerate(periods):
    p = a[a["period"] == period]
    for i, (col, name) in enumerate([("acf", "Autocorrelation"), ("pacf", "Partial autocorrelation")]):
        ax = axes[i, j]
        bound = p["bound"].iloc[0]
        ax.axhspan(-bound, bound, color=ps.GRID, alpha=0.8, linewidth=0)
        ax.axhline(0, color=ps.REFERENCE, linewidth=0.8)
        out_ = (p[col].abs() > bound).to_numpy()
        colours = [ps.PALETTE[7] if o else ps.PALETTE[0] for o in out_]
        ax.vlines(p["lag"], 0, p[col], colors=colours, linewidth=2)
        ax.scatter(p["lag"], p[col], s=16, color=colours, zorder=3)
        ax.set_xticks([1, 6, 12, 18, 24])
        ax.tick_params(length=0)
        if j == 0:
            ax.set_ylabel(name)
        if i == 0:
            ax.set_title(f"{period} ({int(p['n_months'].iloc[0])} months)", fontsize=11)
        if i == 1:
            ax.set_xlabel("Lag (months)")
fig.suptitle("Autocorrelation of the STL remainder, cancer deaths per day, Brazil", x=0.01, ha="left",
             fontsize=13, fontweight="bold", color=ps.TEXT)
fig.text(0.01, 0.925, "Grey band: 95% limits for white noise · red: lags outside the band", fontsize=9.5,
         color=ps.TEXT2)
fig.tight_layout(rect=(0, 0, 1, 0.94))
fig.savefig(sm.output.acf, dpi=200)
plt.close(fig)
# </figure>
