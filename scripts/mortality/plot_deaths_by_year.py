"""Line charts of yearly cancer deaths: total, and the most frequent cancer sites.

Snakemake script. Reads results/deaths_by_year.tsv and results/deaths_by_year_site.tsv; the number of
sites shown comes from config `plots.top_sites` (at most 8: one fixed palette slot per site).
"""
import sys

import pandas as pd
from matplotlib.ticker import MaxNLocator

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.scriptdir)
import plot_style as ps  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()
PALETTE, TEXT, TEXT2 = ps.PALETTE, ps.TEXT, ps.TEXT2
thousands = ps.THOUSANDS


def style_years(ax, years):
    ax.set_xlim(years.min() - 0.5, years.max() + 0.5)
    ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=10))
    ax.yaxis.set_major_formatter(thousands)
    ax.set_ylim(bottom=0)
    ax.set_xlabel("Year of death")
    ax.tick_params(length=0)


total = pd.read_csv(sm.input.total, sep="\t")
by_site = pd.read_csv(sm.input.by_site, sep="\t")
population = pd.read_csv(sm.input.population, sep="\t")
top_n = int(sm.config["plots"]["top_sites"])
if not 1 <= top_n <= len(PALETTE):
    raise ValueError(f"plots.top_sites must be 1-{len(PALETTE)}, got {top_n}")
first, last = total["year"].min(), total["year"].max()

# <figure name="deaths_by_year">
# Cancer deaths (left axis) and resident population (right axis, available from 2000 only).
# Both axes start at 0, so the slopes of the two lines show their relative growth.
fig, ax = plt.subplots(figsize=(9.5, 4.8))
deaths_line, = ax.plot(total["year"], total["deaths"], color=PALETTE[0], linewidth=2, label="Cancer deaths (left axis)")
for _, row in total.iloc[[0, -1]].iterrows():  # label only the first and last year
    ax.scatter(row["year"], row["deaths"], s=40, color=PALETTE[0], edgecolor="white", linewidth=1.5, zorder=3)
    ax.annotate(f"{row['deaths']:,.0f}", (row["year"], row["deaths"]), textcoords="offset points",
                xytext=(0, 9), ha="center", fontsize=9, color=TEXT)
style_years(ax, total["year"])
ax.set_ylim(top=total["deaths"].max() * 1.12)
ax.set_ylabel("Cancer deaths")

ax2 = ax.twinx()
pop_line, = ax2.plot(population["year"], population["population"] / 1e6, color=PALETTE[1], linewidth=2,
                     linestyle=(0, (5, 2)), marker="o", markersize=4, markeredgecolor="white",
                     markeredgewidth=0.8, label="Population (right axis, one marker per year)")
for (_, row), offset in zip(population.iloc[[0, -1]].iterrows(), [(-8, -3), (-8, -15)]):  # left of the line ends
    ax2.annotate(f"{row['population'] / 1e6:.1f} M", (row["year"], row["population"] / 1e6),
                 textcoords="offset points", xytext=offset, ha="right", fontsize=9, color=TEXT)
# Extra headroom keeps the population line end below the deaths line end (no label collision)
ax2.set_ylim(0, population["population"].max() / 1e6 * 1.35)
ax2.set_ylabel("Population (millions)")
ax2.spines["right"].set_visible(True)
ax2.grid(False)
ax2.tick_params(length=0)

ax.legend(handles=[deaths_line, pop_line], frameon=False, loc="lower right", labelcolor=TEXT)
ax.set_title(f"Cancer deaths and population per year, Brazil, {first}–{last}", pad=22)
ax.text(0, 1.01, f"Underlying cause ICD-10 C00–C97 · DATASUS SIM · population: DATASUS POPSVS "
        f"({population['year'].min()}–{population['year'].max()})", transform=ax.transAxes,
        fontsize=9, color=TEXT2, va="bottom")
fig.tight_layout()
fig.savefig(sm.output.total, dpi=ps.DPI)
plt.close(fig)
# </figure>

# <figure name="deaths_by_year_site">
# Sites ranked by deaths over the whole period (counts); the y axis is their age-standardised rate
# (both sexes, Brazil, results/asr_by_year.tsv). Colour follows the fixed rank order.
asr = pd.read_csv(sm.input.asr, sep="\t")
asr = asr[(asr["area"] == "Brazil") & (asr["sex"] == "all")]
rank = by_site.groupby(["code", "site"])["deaths"].sum().sort_values(ascending=False)
top = rank.head(top_n).reset_index()
missing = set(top["code"]) - set(asr["codes"])
if missing:
    raise ValueError(f"Top sites without age-standardised rates (add them to config asr.sites): {sorted(missing)}")
fig, ax = plt.subplots(figsize=(10, 5.4))
lines = {}
for colour, (_, s) in zip(PALETTE, top.iterrows()):
    d = asr[asr["codes"] == s["code"]].sort_values("year")
    (lines[s["code"]],) = ax.plot(d["year"], d["asr"], color=colour, linewidth=2,
                                  label=f"{s['site']} ({s['code']})")
a_last = asr["year"].max()
end = asr[(asr["year"] == a_last) & asr["codes"].isin(top["code"])].sort_values("asr", ascending=False)
ax.legend([lines[c] for c in end["codes"]], [f"{lines[c].get_label()}  {v:.1f}" for c, v in zip(end["codes"], end["asr"])],
          frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1), title=f"Ordered by {a_last} rate",
          title_fontproperties={"size": 9}, labelcolor=TEXT, handlelength=1.8)
style_years(ax, asr["year"])
ax.set_ylim(0, asr[asr["codes"].isin(top["code"])]["asr"].max() * 1.12)
ax.set_ylabel("Age-standardised deaths per 100,000")
ax.set_title(f"Age-standardised cancer death rate by site, the {top_n} sites with most deaths, "
             f"{asr['year'].min()}–{a_last}", pad=22)
ax.text(0, 1.01, "Both sexes (breast and prostate also per 100,000 of the whole population) · Segi–Doll world "
        "standard · ICD-10 3-character site", transform=ax.transAxes, fontsize=9, color=TEXT2, va="bottom")
fig.tight_layout()
fig.savefig(sm.output.by_site, dpi=ps.DPI)
plt.close(fig)
# </figure>
