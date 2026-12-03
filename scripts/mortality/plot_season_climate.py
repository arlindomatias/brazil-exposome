"""Seasonality of cancer deaths and climate by region (Snakemake script): three panels stacked vertically,
sharing the month axis: STL seasonal effect of cancer deaths per day, mean temperature and mean relative
humidity (INMET normals 1991-2020, population-weighted). Brazil in black, regions in the fixed palette
order used by the other regional figures. Reads results/stl_seasonal_by_region.tsv and
results/climate_normals_region_month.tsv.
"""
import sys

import pandas as pd
from matplotlib.lines import Line2D

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.scriptdir)
import plot_style as ps  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()

# <figure name="season_climate_by_region">
REGIONS = ["North", "Northeast", "Southeast", "South", "Center-West"]
STYLE = {"Brazil": dict(color=ps.TEXT, linewidth=2.8, zorder=4)}
STYLE.update({r: dict(color=c, linewidth=1.9, zorder=3) for r, c in zip(REGIONS, ps.PALETTE)})
season = pd.read_csv(sm.input.season, sep="\t")
clim = pd.read_csv(sm.input.climate, sep="\t")
vars_ = list(sm.config["climate"]["normals"]["variables"])
fig, axes = plt.subplots(3, 1, figsize=(10, 11), sharex=True)
panels = [(axes[0], season.rename(columns={"seasonal_pct_mean": "value"}), "Cancer deaths per day,\nseasonal effect (%)",
           "Cancer deaths per day: STL seasonal effect (mean over years)")]
for ax, var in zip(axes[1:], vars_):
    vc = sm.config["climate"]["normals"]["variables"][var]
    panels.append((ax, clim[clim["variable"] == var], f"{vc['label']} ({vc['unit']})", f"{vc['label']} (INMET normals 1991–2020)"))
for ax, data, ylabel, name in panels:
    for area, st in STYLE.items():
        s = data[data["area"] == area].sort_values("month")
        ax.plot(s["month"], s["value"], marker="o", markersize=3.5, **st)
    ax.set_ylabel(ylabel)
    ax.set_title(name, loc="left", fontsize=11, color=ps.TEXT, fontweight="bold")
    ax.tick_params(length=0)
axes[0].axhline(0, color=ps.REFERENCE, linewidth=1, zorder=1)
axes[-1].set_xticks(range(1, 13), ps.MONTHS)
axes[-1].set_xlim(0.7, 12.3)
axes[-1].set_xlabel("Month")
handles = [Line2D([], [], marker="o", markersize=3.5, label=a, **{k: v for k, v in st.items() if k != "zorder"})
           for a, st in STYLE.items()]
fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.80, 0.93), frameon=False, labelcolor=ps.TEXT)
summ = pd.read_csv(sm.input.summary, sep="\t")
first, last = int(summ["first_year"].min()), int(summ["last_year"].max())
fig.suptitle("Seasonality of cancer deaths and climate, Brazil and regions", x=0.01, ha="left", fontsize=14,
             fontweight="bold", color=ps.TEXT)
fig.text(0.01, 0.948, f"Deaths {first}–{last}, region of residence · climate: station means per state, states "
         "weighted by population", fontsize=9.5, color=ps.TEXT2)
fig.tight_layout(rect=(0, 0, 0.80, 0.955))
fig.savefig(sm.output[0], dpi=200)
plt.close(fig)
# </figure>
