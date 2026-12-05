"""Grid of municipal maps: census years (rows) x variables of one exposome layer (columns) (Snakemake script).

Config `maps.grids.<grid>` (the `grid` wildcard): `layer` (reads results/layer_<layer>.tsv and its dictionary),
`years` (rows), `variables` (columns), `rows` (row label: `window` = the climate window from the dictionary note, or
`year`), `title`, `note`. Same palette as the cancer project's INMET climate figure: diverging heatmap palette of
plot_style. One scale per column (variable), shared by its rows so the census years compare directly: blue = lowest
municipality in any row, white = Brazil's population-weighted mean over all rows (each census year weighted by its
own population, data/population_municipality_sex_age.tsv.gz), red = highest; each arm scaled to its own extreme.
Each panel prints that year's Brazil mean and range. Municipalities without a value are grey (plot_style.HEATMAP_NA)
and left out of the means and the range. Outlines from scripts/geo/outline.py (no municipal borders, white states,
thin black country outline).
"""
import os
import sys
import textwrap

import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.patches import Patch

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "mortality"))
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "geo"))
import plot_style as ps  # noqa: E402
from mesh import load_mesh  # noqa: E402
import outline  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()
cfg = sm.config["maps"]["grids"][sm.wildcards.grid]
years, variables = [int(y) for y in cfg["years"]], list(cfg["variables"])
layer = pd.read_csv(sm.input.layer, sep="\t", dtype={"mun": str})
meta = pd.read_csv(sm.input.dictionary, sep="\t")
pop = pd.read_csv(sm.input.population, sep="\t", dtype={"mun": str}, usecols=["mun", "year", "population"])
pop = pop[pop["year"].isin(years)].groupby(["year", "mun"])["population"].sum()
codes, shapes, state_lines = load_mesh(sm.input.municipalities, sm.input.states)
missing_vars = set(variables) - set(layer.columns)
if missing_vars:
    raise ValueError(f"not in {sm.input.layer}: {sorted(missing_vars)}")

values, weights, row_label = {}, {}, {}
for y in years:
    ly = layer[layer["year"] == y].set_index("mun").reindex(codes)
    w = pop.loc[y].reindex(codes)
    if w.isna().any():
        raise ValueError(f"{y}: mesh municipalities without population")
    for var in variables:
        values[y, var] = ly[var]
    weights[y] = w
    if cfg["rows"] == "window":
        note = meta[(meta["year"] == y) & (meta["variable"] == variables[0])]["note"].iloc[0]
        row_label[y] = note.split(";")[0].replace("Mean of ", "").replace("-", "–")
    else:
        row_label[y] = str(y)
labels = meta.drop_duplicates("variable").set_index("variable")["label"]


def wmean(v, w):
    ok = v.notna()
    return float(np.average(v[ok], weights=w[ok]))


# <figure name="grid_municipality_map">
cmap = LinearSegmentedColormap.from_list("div", ps.HEATMAP)
fig, axes = plt.subplots(len(years), len(variables), figsize=(4.3 * len(variables), 4.6 * len(years) + 1.2))
axes = np.atleast_2d(axes)
fig.subplots_adjust(left=0.04, right=0.99, top=0.895, bottom=0.075, wspace=0.03, hspace=0.06)
border, any_missing = None, False
for j, var in enumerate(variables):
    allv = pd.concat([values[y, var] for y in years])
    allw = pd.concat([weights[y] for y in years])
    centre = wmean(allv, allw)
    lo, hi = allv.min(), allv.max()
    norm = TwoSlopeNorm(vcenter=centre, vmin=lo, vmax=hi)
    fmt = ".0f" if max(abs(lo), abs(hi)) >= 100 else ".1f"
    for i, y in enumerate(years):
        ax, v = axes[i, j], values[y, var]
        if v.isna().all():
            raise ValueError(f"{var} has no value in {y}")
        br = wmean(v, weights[y])
        polys, colours = [], []
        for code, rs in zip(codes, shapes):
            x = v[code]
            polys += rs
            colours += [ps.HEATMAP_NA if pd.isna(x) else cmap(norm(x))] * len(rs)
        border = outline.draw(ax, polys, colours, state_lines, border)
        ax.autoscale_view()
        ax.set_aspect(1 / np.cos(np.radians(15)))
        ax.axis("off")
        n_na = int(v.isna().sum())
        any_missing |= n_na > 0
        ax.text(0.02, 0.02, f"Brazil {br:{fmt}}\n{v.min():{fmt}} to {v.max():{fmt}}"
                + (f"\n{n_na} without value" if n_na else ""), transform=ax.transAxes, fontsize=8.5,
                color=ps.TEXT2, va="bottom")
        if i == 0:
            ax.set_title(textwrap.fill(labels[var], 40), fontsize=11, fontweight="bold", color=ps.TEXT, pad=10,
                         loc="left")
        if j == 0:
            ax.text(-0.04, 0.5, row_label[y], transform=ax.transAxes, rotation=90, ha="right", va="center",
                    fontsize=12, fontweight="bold", color=ps.TEXT)
        print(f"{y} {var}: Brazil {br:.2f}, min {v.min():.2f} ({v.idxmin()}), max {v.max():.2f} ({v.idxmax()}), "
              f"missing {n_na}", file=sys.stderr)
    pos = axes[-1, j].get_position()   # colour bar in its own axis under the column
    cax = fig.add_axes([pos.x0 + 0.1 * pos.width, pos.y0 - 0.03, 0.8 * pos.width, 0.011])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal")
    cb.set_ticks([lo, centre, hi], labels=[f"{lo:{fmt}}", f"Brazil {centre:{fmt}}", f"{hi:{fmt}}"])
    cb.ax.tick_params(labelsize=9, colors=ps.TEXT2, length=0)
    cb.outline.set_visible(False)
    print(f"{var}: scale {lo:.2f} – centre {centre:.2f} – {hi:.2f}", file=sys.stderr)
if any_missing:
    fig.legend(handles=[Patch(facecolor=ps.HEATMAP_NA, label="no value")], loc="lower left",
               bbox_to_anchor=(0.01, 0.005), frameon=False, fontsize=9, labelcolor=ps.TEXT2)
fig.suptitle(cfg["title"], x=0.02, y=0.99, ha="left", fontsize=15, fontweight="bold", color=ps.TEXT)
header = (" ".join(cfg["note"].split()) + " · one colour scale per column: white = Brazil's mean over the "
          f"{len(years)} rows (municipalities weighted by population), blue below, red above")
fig.text(0.02, 0.966, textwrap.fill(header, 190), fontsize=9.5, color=ps.TEXT2, va="top")
fig.savefig(sm.output[0], dpi=ps.DPI)
plt.close(fig)
# </figure>
