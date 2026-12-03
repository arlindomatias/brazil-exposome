"""Line charts by region and for Brazil: cancer share of all deaths, and cancer deaths per 100,000
inhabitants. Snakemake script; reads results/cancer_by_region_year.tsv.
"""
import sys

import pandas as pd
from matplotlib.ticker import FuncFormatter, MaxNLocator

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.scriptdir)
import plot_style as ps  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()
data = pd.read_csv(sm.input.table, sep="\t")

# Fixed colour per area (never by rank): Brazil in the text ink, thicker; regions in palette order
REGIONS = ["North", "Northeast", "Southeast", "South", "Center-West"]
STYLE = {"Brazil": dict(color=ps.TEXT, linewidth=2.8, zorder=4)}
STYLE.update({r: dict(color=c, linewidth=2, zorder=3) for r, c in zip(REGIONS, ps.PALETTE)})


def lines(ax, column, fmt):
    d = data.dropna(subset=[column])
    years = d["year"]
    for area, style in STYLE.items():
        a = d[d["area"] == area]
        ax.plot(a["year"], a[column], label=area, **style)
    # Legend in the order of the last-year values, so it reads like the line ends
    last = d[d["year"] == years.max()].sort_values(column, ascending=False)
    handles = {h.get_label(): h for h in ax.get_lines()}
    ax.legend([handles[a] for a in last["area"]],
              [f"{a}  ({fmt(v)})" for a, v in zip(last["area"], last[column])],
              frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1), labelcolor=ps.TEXT,
              title=f"Ordered by {years.max()}", title_fontproperties={"size": 9}, handlelength=1.8)
    ax.set_xlim(years.min() - 0.5, years.max() + 0.5)
    ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=10))
    ax.set_ylim(0, d[column].max() * 1.12)
    ax.set_xlabel("Year of death")
    ax.tick_params(length=0)
    return years.min(), years.max()


# <figure name="cancer_share_of_deaths">
fig, ax = plt.subplots(figsize=(10, 5.2))
first, last = lines(ax, "pct_of_deaths", lambda v: f"{v:.1f}%")
ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:.0f}%"))
ax.set_ylabel("Cancer deaths / deaths of all causes")
ps.title(ax, f"Share of all deaths caused by cancer, Brazil and regions, {first}–{last}",
         "Underlying cause ICD-10 C00–C97 · region of residence · DATASUS SIM")
fig.tight_layout()
fig.savefig(sm.output.share, dpi=200)
plt.close(fig)
# </figure>

# <figure name="cancer_rate_per_100k">
fig, ax = plt.subplots(figsize=(10, 5.2))
first, last = lines(ax, "rate_per_100k", lambda v: f"{v:.1f}")
ax.yaxis.set_major_formatter(ps.THOUSANDS)
ax.set_ylabel("Cancer deaths per 100,000 inhabitants")
ps.title(ax, f"Cancer deaths per 100,000 inhabitants, Brazil and regions, {first}–{last}",
         "Crude rate (not age-standardised) · DATASUS SIM and POPSVS")
fig.tight_layout()
fig.savefig(sm.output.rate, dpi=200)
plt.close(fig)
# </figure>
