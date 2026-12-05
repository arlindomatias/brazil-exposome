"""Maps of the climate per municipality, one census-year window (Snakemake script).

Same layout as the cancer project's INMET figure (scripts/climate/plot_climate_map.py): 2 x 2 maps (config
`maps.climate.variables`, exactly 4), municipalities coloured with the diverging heatmap palette of plot_style
(blue = lowest municipality, white = Brazil's population-weighted mean, red = highest; each arm scaled to its own
extreme); white state lines, thin black country outline. Values = physical-layer columns of census year `maps.climate.year` (BR-DWGD 0.1° grid, area-weighted mean
over each municipality, mean of the complete years in the window); no station dots (gridded data). Brazil's mean
weights municipalities by their population in that year (data/population_municipality_sex_age.tsv.gz).
"""
import os
import sys

import numpy as np
import pandas as pd
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "mortality"))
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "geo"))
import plot_style as ps  # noqa: E402
from mesh import load_mesh  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()
cfg = sm.config["maps"]["climate"]
year, variables = int(cfg["year"]), list(cfg["variables"])
if len(variables) != 4:
    raise ValueError(f"the 2 x 2 climate map needs exactly 4 variables, got {len(variables)}")
phys = pd.read_csv(sm.input.physical, sep="\t", dtype={"mun": str})
phys = phys[phys["year"] == year].set_index("mun")
meta = pd.read_csv(sm.input.dictionary, sep="\t")
meta = meta[meta["year"] == year].set_index("variable")
pop = pd.read_csv(sm.input.population, sep="\t", dtype={"mun": str}, usecols=["mun", "year", "population"])
pop = pop[pop["year"] == year].groupby("mun")["population"].sum()
codes, shapes, state_lines = load_mesh(sm.input.municipalities, sm.input.states)
missing = set(codes) - set(phys.index) | set(codes) - set(pop.index)
if missing:
    raise ValueError(f"{len(missing)} mesh municipalities without climate or population in {year}")


def country_border(rings):
    """Segments of the state rings that belong to one state only = the country's outline (shared state borders
    appear twice in the IBGE mesh, with identical vertices)."""
    count, seg = {}, {}
    for r in rings:
        pts = [tuple(np.round(x, 6)) for x in r]
        for a, b in zip(pts, pts[1:]):
            if a != b:
                key = frozenset((a, b))
                count[key] = count.get(key, 0) + 1
                seg[key] = (a, b)
    return [seg[k] for k, n in count.items() if n == 1]


border = country_border(state_lines)
window = meta.loc[variables[0], "note"].split(";")[0].replace("Mean of ", "").replace("-", "–")

# <figure name="climate_municipality_map">
cmap = LinearSegmentedColormap.from_list("div", ps.HEATMAP)
fig, axes = plt.subplots(2, 2, figsize=(12, 13.2))
for ax, var in zip(axes.flat, variables):
    v = phys[var].reindex(codes)
    br = float(np.average(v, weights=pop.reindex(codes)))
    norm = TwoSlopeNorm(vcenter=br, vmin=v.min(), vmax=v.max())
    polys, colours = [], []
    for code, rs in zip(codes, shapes):
        polys += rs
        colours += [cmap(norm(v[code]))] * len(rs)
    # edges in the fill colour close the hairline gaps between neighbouring polygons
    ax.add_collection(PolyCollection(polys, facecolors=colours, edgecolors=colours, linewidths=0.25))
    ax.add_collection(PolyCollection(state_lines, facecolors="none", edgecolors="white", linewidths=0.5))
    ax.add_collection(LineCollection(border, colors="black", linewidths=0.3))   # country outline only
    ax.autoscale_view()
    ax.set_aspect(1 / np.cos(np.radians(15)))
    ax.axis("off")
    ps.title(ax, meta.loc[var, "label"], f"Brazil {br:.1f} · municipalities {v.min():.1f} to {v.max():.1f}")
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), ax=ax, orientation="horizontal",
                      fraction=0.045, pad=0.02, shrink=0.8)
    cb.set_ticks([v.min(), br, v.max()], labels=[f"{v.min():.1f}", f"Brazil {br:.1f}", f"{v.max():.1f}"])
    cb.ax.tick_params(labelsize=9, colors=ps.TEXT2, length=0)
    cb.outline.set_visible(False)
    print(f"{var}: Brazil {br:.2f}, min {v.min():.2f} ({v.idxmin()}), max {v.max():.2f} ({v.idxmax()})",
          file=sys.stderr)
fig.suptitle(f"Climate by municipality, Brazil, mean of {window} (BR-DWGD gridded data)", x=0.02, ha="left",
             fontsize=14, fontweight="bold", color=ps.TEXT)
fig.text(0.02, 0.957, "0.1° grid, area-weighted mean over each municipality · white = Brazil's mean (municipalities "
         f"weighted by {year} population) · blue below, red above", fontsize=9.5, color=ps.TEXT2)
fig.tight_layout(rect=(0, 0, 1, 0.95), h_pad=3)
fig.savefig(sm.output[0], dpi=ps.DPI)
plt.close(fig)
# </figure>
