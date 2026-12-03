"""Monthly cancer deaths: line chart over the whole period, and a radar chart of each month's share of
its year's deaths (mean and range across years). Snakemake script.
"""
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.scriptdir)
import plot_style as ps  # noqa: E402
import matplotlib.dates as mdates  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()
monthly = pd.read_csv(sm.input.monthly, sep="\t")
share = pd.read_csv(sm.input.share, sep="\t").sort_values("month")
monthly["date"] = pd.to_datetime(dict(year=monthly["year"], month=monthly["month"], day=1))
first, last = monthly["year"].min(), monthly["year"].max()

# <figure name="deaths_by_month">
fig, ax = plt.subplots(figsize=(10, 4.8))
ax.plot(monthly["date"], monthly["deaths"], color=ps.PALETTE[0], linewidth=1.5)
for _, row in monthly.iloc[[0, -1]].iterrows():  # label only the first and last month
    ax.scatter(row["date"], row["deaths"], s=30, color=ps.PALETTE[0], edgecolor="white", linewidth=1.2, zorder=3)
    ax.annotate(f"{row['deaths']:,.0f}\n{ps.MONTHS[row['month'] - 1]} {row['year']}", (row["date"], row["deaths"]),
                textcoords="offset points", xytext=(0, 9), ha="center", fontsize=9, color=ps.TEXT)
ax.set_xlim(monthly["date"].min() - pd.DateOffset(months=6), monthly["date"].max() + pd.DateOffset(months=6))
ax.xaxis.set_major_locator(mdates.YearLocator(2))
ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
ax.yaxis.set_major_formatter(ps.THOUSANDS)
ax.set_ylim(0, monthly["deaths"].max() * 1.15)
ax.set_xlabel("Month of death")
ax.set_ylabel("Deaths per month")
ax.tick_params(length=0)
ps.title(ax, f"Cancer deaths per month, Brazil, {first}–{last}",
         f"{len(monthly)} months · underlying cause ICD-10 C00–C97 · DATASUS SIM")
fig.tight_layout()
fig.savefig(sm.output.line, dpi=200)
plt.close(fig)
# </figure>

# <figure name="monthly_share_radar">
# Each month's share of its year's deaths: mean across years, with the min-max range across years.
# Months run clockwise from January at the top; the radius starts at 0 so areas are not exaggerated.
angles = np.linspace(0, 2 * np.pi, 12, endpoint=False)
closed = np.append(angles, angles[0])
close = lambda col: np.append(share[col].values, share[col].values[0])  # noqa: E731
uniform = 100 / 12

fig = plt.figure(figsize=(7.5, 7.5))
ax = fig.add_subplot(projection="polar")
ax.set_theta_offset(np.pi / 2)
ax.set_theta_direction(-1)
ax.fill_between(closed, close("min_share_pct"), close("max_share_pct"), color=ps.PALETTE[0], alpha=0.18,
                linewidth=0, label=f"Range across years ({first}–{last})")
ax.plot(closed, np.full_like(closed, uniform), color=ps.REFERENCE, linewidth=1.2, linestyle=(0, (4, 3)),
        label=f"Equal share (100/12 = {uniform:.2f}%)")
ax.plot(closed, close("mean_share_pct"), color=ps.PALETTE[0], linewidth=2, marker="o", markersize=4,
        markeredgecolor="white", markeredgewidth=0.8, label="Mean share")
ax.set_xticks(angles)
ax.set_xticklabels(ps.MONTHS, color=ps.TEXT)
r_max = share["max_share_pct"].max() * 1.08
ax.set_ylim(0, r_max)
# Labelled rings at 2/4/6% only: the data all lie near the 8.33% equal share (dashed, in the legend),
# so a labelled ring at 8% would sit under the lines
ticks = np.array([2, 4, 6])
ax.set_yticks(ticks)
ax.set_yticklabels([f"{t:g}%" for t in ticks], fontsize=8, color=ps.TEXT2)
ax.set_rlabel_position(105)  # between the Apr and May spokes
ax.grid(color=ps.GRID, linewidth=0.8)
ax.spines["polar"].set_color(ps.GRID)
ax.set_title(f"Share of each year's cancer deaths by month, Brazil, {first}–{last}", pad=28, loc="center")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.06), ncol=1, frameon=False, labelcolor=ps.TEXT)
fig.tight_layout()
fig.savefig(sm.output.radar, dpi=200)
plt.close(fig)
# </figure>
