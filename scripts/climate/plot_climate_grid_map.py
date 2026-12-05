"""Maps of the climate per municipality: census-year windows (rows) x variables (columns) (Snakemake script).

Same palette as the cancer project's INMET figure (scripts/climate/plot_climate_map.py): diverging heatmap palette of
plot_style. One scale per column (variable), shared by its rows so the census years compare directly: blue = lowest
municipality in any row, white = Brazil's population-weighted mean over all rows (each census year weighted by its
own population), red = highest; each arm scaled to its own extreme. Each panel's subtitle gives that year's Brazil
mean. Values = physical-layer columns of the census years in config `maps.climate.years` (BR-DWGD 0.1° grid,
area-weighted mean over each municipality, mean of the complete years within +- climate.window years); no station
dots (gridded data). Population from data/population_municipality_sex_age.tsv.gz. Outlines from
scripts/geo/outline.py (no municipal borders, white states, thin black country outline).
"""
import os
import sys

import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "mortality"))
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "geo"))
import plot_style as ps  # noqa: E402
from mesh import load_mesh  # noqa: E402
import outline  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()
cfg = sm.config["maps"]["climate"]
years, variables = [int(y) for y in cfg["years"]], list(cfg["variables"])
phys = pd.read_csv(sm.input.physical, sep="\t", dtype={"mun": str})
meta = pd.read_csv(sm.input.dictionary, sep="\t")
pop = pd.read_csv(sm.input.population, sep="\t", dtype={"mun": str}, usecols=["mun", "year", "population"])
pop = pop[pop["year"].isin(years)].groupby(["year", "mun"])["population"].sum()
codes, shapes, state_lines = load_mesh(sm.input.municipalities, sm.input.states)

values, weights, window = {}, {}, {}
for y in years:
    py = phys[phys["year"] == y].set_index("mun").reindex(codes)
    w = pop.loc[y].reindex(codes)
    if py[variables].isna().any().any() or w.isna().any():
        raise ValueError(f"{y}: mesh municipalities without climate or population")
    for var in variables:
        values[y, var] = py[var]
    weights[y] = w
    note = meta[(meta["year"] == y) & (meta["variable"] == variables[0])]["note"].iloc[0]
    window[y] = note.split(";")[0].replace("Mean of ", "").replace("-", "–")
labels = meta.drop_duplicates("variable").set_index("variable")["label"]

# <figure name="climate_municipality_map">
cmap = LinearSegmentedColormap.from_list("div", ps.HEATMAP)
fig, axes = plt.subplots(len(years), len(variables), figsize=(4.3 * len(variables), 4.6 * len(years) + 1.2))
axes = np.atleast_2d(axes)
fig.subplots_adjust(left=0.04, right=0.99, top=0.915, bottom=0.075, wspace=0.03, hspace=0.06)
border = None
for j, var in enumerate(variables):
    allv = pd.concat([values[y, var] for y in years])
    centre = float(np.average(allv, weights=pd.concat([weights[y] for y in years])))
    norm = TwoSlopeNorm(vcenter=centre, vmin=allv.min(), vmax=allv.max())
    for i, y in enumerate(years):
        ax, v = axes[i, j], values[y, var]
        br = float(np.average(v, weights=weights[y]))
        polys, colours = [], []
        for code, rs in zip(codes, shapes):
            polys += rs
            colours += [cmap(norm(v[code]))] * len(rs)
        border = outline.draw(ax, polys, colours, state_lines, border)
        ax.autoscale_view()
        ax.set_aspect(1 / np.cos(np.radians(15)))
        ax.axis("off")
        ax.text(0.02, 0.02, f"Brazil {br:.1f}\n{v.min():.1f} to {v.max():.1f}", transform=ax.transAxes,
                fontsize=8.5, color=ps.TEXT2, va="bottom")
        if i == 0:
            ax.set_title(labels[var], fontsize=11, fontweight="bold", color=ps.TEXT, pad=10)
        if j == 0:
            ax.text(-0.04, 0.5, window[y], transform=ax.transAxes, rotation=90, ha="right", va="center",
                    fontsize=12, fontweight="bold", color=ps.TEXT)
        print(f"{y} {var}: Brazil {br:.2f}, min {v.min():.2f} ({v.idxmin()}), max {v.max():.2f} ({v.idxmax()})",
              file=sys.stderr)
    pos = axes[-1, j].get_position()   # colour bar in its own axis under the column
    cax = fig.add_axes([pos.x0 + 0.1 * pos.width, pos.y0 - 0.03, 0.8 * pos.width, 0.011])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal")
    cb.set_ticks([allv.min(), centre, allv.max()],
                 labels=[f"{allv.min():.1f}", f"Brazil {centre:.1f}", f"{allv.max():.1f}"])
    cb.ax.tick_params(labelsize=9, colors=ps.TEXT2, length=0)
    cb.outline.set_visible(False)
    print(f"{var}: scale {allv.min():.2f} – centre {centre:.2f} – {allv.max():.2f}", file=sys.stderr)
fig.suptitle("Climate by municipality, Brazil, census years (BR-DWGD gridded data)", x=0.02, y=0.99, ha="left",
             fontsize=15, fontweight="bold", color=ps.TEXT)
fig.text(0.02, 0.958, f"Mean of the years within ±{sm.config['climate']['window']} of each census year · 0.1° grid, "
         "area-weighted mean over each municipality · one colour scale per column: white = Brazil's mean over the "
         "three periods (municipalities weighted by population), blue below, red above", fontsize=9.5,
         color=ps.TEXT2)
fig.savefig(sm.output[0], dpi=ps.DPI)
plt.close(fig)
# </figure>
