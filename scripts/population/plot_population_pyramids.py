"""Population pyramids (men / women by 5-year age group) for Brazil and each region, one figure per census year
(Snakemake script; user request 2026-12-05).

Input: data/population_municipality_sex_age.tsv.gz (POPSVS, mun x year x sex 1 men / 2 women x 5-year age group, top
group open, config `population.age_groups`), data/uf_regions.tsv (region = state of the first 2 digits of the code).
Outputs:
- results/population_pyramids.tsv: year, area, sex, age_group (lower bound), population, share_pct (% of the area's
  total population of that year, both sexes);
- plots/population_pyramid_<year>.png: 2 x 3 panels (config `pyramids.areas`, Brazil first), men to the left, women to
  the right, bars = % of the area's population, so areas of different size compare by shape; one x scale shared by all
  panels and census years; region panels also draw Brazil's pyramid of the same year as a grey outline. Each panel
  gives the total population and the shares under 15 and 65+.
"""
import os
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "mortality"))
import plot_style as ps  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

ps.apply()
cfg = sm.config["pyramids"]
years = [int(y) for y in cfg["years"]]
areas = list(cfg["areas"])
top = int(sm.config["population"]["age_groups"]["top"])
width = int(sm.config["population"]["age_groups"]["width"])
MEN, WOMEN = ps.PALETTE[0], ps.PALETTE[1]

pop = pd.read_csv(sm.input.population, sep="\t", dtype={"mun": str})
pop = pop[pop["year"].isin(years)]
reg = pd.read_csv(sm.input.regions, sep="\t", dtype={"uf": str}).set_index("uf")["region"]
pop["region"] = pop["mun"].str[:2].map(reg)
if pop["region"].isna().any():
    raise ValueError(f"municipalities without region: {pop.loc[pop['region'].isna(), 'mun'].unique()[:5]}")
missing = set(years) - set(pop["year"])
if missing:
    raise ValueError(f"population has no rows for {sorted(missing)}")
ages = sorted(pop["age_group"].unique())
if ages != list(range(0, top + 1, width)):
    raise ValueError(f"unexpected age groups {ages}")

rows = []
for area in areas:
    sub = pop if area == "Brazil" else pop[pop["region"] == area]
    if sub.empty:
        raise ValueError(f"no population for {area}")
    g = sub.groupby(["year", "sex", "age_group"])["population"].sum().reset_index()
    g["area"] = area
    rows.append(g)
tab = pd.concat(rows)
tab["share_pct"] = 100 * tab["population"] / tab.groupby(["year", "area"])["population"].transform("sum")
tab["sex"] = tab["sex"].map({1: "men", 2: "women"})
if tab["sex"].isna().any():
    raise ValueError("sex codes other than 1 and 2")
tab = tab[["year", "area", "sex", "age_group", "population", "share_pct"]].sort_values(["year", "area", "sex", "age_group"])
tab.to_csv(sm.output.table, sep="\t", index=False, float_format="%.4f")

labels = [f"{a}–{a + width - 1}" if a < top else f"{top}+" for a in ages]
xmax = np.ceil(tab["share_pct"].max() + 0.3)
y = np.arange(len(ages))


def summary(t):
    total = t["population"].sum()
    young = t.loc[t["age_group"] < 15, "population"].sum() / total
    old = t.loc[t["age_group"] >= 65, "population"].sum() / total
    return total, 100 * young, 100 * old


# <figure name="population_pyramid">
for year, out in zip(years, sm.output.plots):
    fig, axes = plt.subplots(2, 3, figsize=(14, 10.2), sharex=True, sharey=True)
    ref = tab[(tab["year"] == year) & (tab["area"] == "Brazil")]
    for ax, area in zip(axes.ravel(), areas):
        t = tab[(tab["year"] == year) & (tab["area"] == area)]
        m = t[t["sex"] == "men"].set_index("age_group")["share_pct"].reindex(ages)
        w = t[t["sex"] == "women"].set_index("age_group")["share_pct"].reindex(ages)
        ax.barh(y, -m, height=0.86, color=MEN, edgecolor="white", linewidth=0.6)
        ax.barh(y, w, height=0.86, color=WOMEN, edgecolor="white", linewidth=0.6)
        if area != "Brazil":
            for sex, sign in (("men", -1), ("women", 1)):
                r = ref[ref["sex"] == sex].set_index("age_group")["share_pct"].reindex(ages).to_numpy()
                ax.step(sign * np.r_[r, r[-1]], np.r_[y, y[-1] + 1] - 0.5, where="post", color=ps.TEXT, lw=0.9,
                        alpha=0.55)
        ax.axvline(0, color=ps.REFERENCE, lw=0.8)
        ax.set_xlim(-xmax, xmax)
        ax.set_ylim(-0.6, len(ages) - 0.4)
        ax.set_yticks(y, labels, fontsize=8.5)
        ticks = np.arange(-xmax, xmax + 0.1, 2 if xmax > 6 else 1)
        ax.set_xticks(ticks, [f"{abs(v):g}" for v in ticks], fontsize=8.5)
        ax.grid(axis="x", color=ps.GRID, lw=0.7)
        ax.grid(axis="y", visible=False)
        ax.set_axisbelow(True)
        total, young, old = summary(t)
        ax.set_title(area, fontsize=12.5, loc="left", pad=20)
        ax.text(0, 1.012, f"{total / 1e6:.1f} million · under 15: {young:.1f}% · 65+: {old:.1f}%",
                transform=ax.transAxes, fontsize=8.8, color=ps.TEXT2, va="bottom")
        ax.text(0.03, 0.97, "Men", transform=ax.transAxes, fontsize=9, color=ps.TEXT2, va="top")
        ax.text(0.97, 0.97, "Women", transform=ax.transAxes, fontsize=9, color=ps.TEXT2, va="top", ha="right")
        print(f"{year} {area}: {total:,.0f}; <15 {young:.1f}%; 65+ {old:.1f}%; men "
              f"{100 * t.loc[t['sex'] == 'men', 'population'].sum() / total:.1f}%", file=sys.stderr)
    for ax in axes[-1]:
        ax.set_xlabel("% of the population (both sexes)", fontsize=9)
    handles = [Patch(color=MEN, label="Men"), Patch(color=WOMEN, label="Women"),
               Line2D([], [], color=ps.TEXT, lw=0.9, alpha=0.55, label=f"Brazil {year} (outline on the regions)")]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, fontsize=10, bbox_to_anchor=(0.5, 0.0))
    fig.suptitle(f"Population pyramids, Brazil and regions, {year}", x=0.02, ha="left", y=0.985, fontsize=15,
                 fontweight="bold")
    fig.text(0.02, 0.945, "Share of each 5-year age group and sex in the total population of the area (DATASUS POPSVS "
             f"municipal estimates, {year}); same scale in every panel and census year; {top}+ is an open group.",
             fontsize=9.2, color=ps.TEXT2)
    fig.subplots_adjust(left=0.07, right=0.985, top=0.88, bottom=0.1, wspace=0.12, hspace=0.32)
    fig.savefig(out, dpi=ps.DPI)
    plt.close(fig)
# </figure>
