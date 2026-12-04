"""Seasonality of cancer deaths and climate by region (Snakemake script): a large panel on the left with
the STL seasonal effect of cancer deaths per day, and a 2 x 2 grid on the right with one panel per climate
variable of config `climate.normals.variables` (mean temperature, relative humidity, sunshine hours per
day, rainfall per day; INMET normals 1991-2020, population-weighted). All panels share the month axis. Brazil in black, regions in the fixed region colours
shared by the other regional figures (plot_style.REGION_COLOURS). Reads results/stl_seasonal_by_region.tsv and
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
STYLE = {"Brazil": dict(color=ps.TEXT, linewidth=2.8, zorder=4)}
STYLE.update({r: dict(color=c, linewidth=1.9, zorder=3) for r, c in ps.REGION_COLOURS.items()})
season = pd.read_csv(sm.input.season, sep="\t")
clim = pd.read_csv(sm.input.climate, sep="\t")
vars_ = list(sm.config["climate"]["normals"]["variables"])
if len(vars_) != 4:
    raise ValueError(f"The layout has 4 climate panels; config has {len(vars_)} variables")
fig = plt.figure(figsize=(18, 8.6))
gs = fig.add_gridspec(2, 3, width_ratios=[1.35, 1, 1])
axes = [fig.add_subplot(gs[:, 0])]
axes += [fig.add_subplot(gs[i, j], sharex=axes[0]) for i in range(2) for j in (1, 2)]
panels = [(axes[0], season.rename(columns={"seasonal_pct_mean": "value"}), "Cancer deaths per day,\nseasonal effect (%)",
           "Cancer deaths per day: STL seasonal effect (mean over years)")]
for ax, var in zip(axes[1:], vars_):
    vc = sm.config["climate"]["normals"]["variables"][var]
    panels.append((ax, clim[clim["variable"] == var], f"{vc['label']} ({vc['unit']})", vc["label"]))
for ax, data, ylabel, name in panels:
    for area, st in STYLE.items():
        s = data[data["area"] == area].sort_values("month")
        ax.plot(s["month"], s["value"], marker="o", markersize=3.5, **st)
    ax.set_ylabel(ylabel)
    ax.set_title(name, loc="left", fontsize=11, color=ps.TEXT, fontweight="bold")
    ax.tick_params(length=0)
axes[0].axhline(0, color=ps.REFERENCE, linewidth=1, zorder=1)
axes[0].set_xticks(range(1, 13), ps.MONTHS)
axes[0].set_xlim(0.7, 12.3)
for ax in [axes[0]] + axes[3:]:
    ax.set_xlabel("Month")
for ax in axes[1:3]:
    ax.tick_params(labelbottom=False)
handles = [Line2D([], [], marker="o", markersize=3.5, label=a, **{k: v for k, v in st.items() if k != "zorder"})
           for a, st in STYLE.items()]
fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.0), ncol=len(handles), frameon=False,
           labelcolor=ps.TEXT)
summ = pd.read_csv(sm.input.summary, sep="\t")
first, last = int(summ["first_year"].min()), int(summ["last_year"].max())
fig.suptitle("Seasonality of cancer deaths and climate, Brazil and regions", x=0.01, ha="left", fontsize=14,
             fontweight="bold", color=ps.TEXT)
fig.text(0.01, 0.937, f"Deaths {first}–{last}, region of residence · climate: INMET normals 1991–2020, station "
         "means per state, states weighted by population", fontsize=9.5, color=ps.TEXT2)
fig.tight_layout(rect=(0, 0.05, 1, 0.94))
fig.savefig(sm.output[0], dpi=ps.DPI)
plt.close(fig)
# </figure>
