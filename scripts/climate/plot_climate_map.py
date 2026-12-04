"""Maps of the recent climate per municipality (Snakemake script).

One map per climate variable (2 x 2; config `climate.stations.variables` must have exactly 4), municipalities
coloured with the diverging heatmap palette of plot_style (blue = lowest municipality, white = Brazil's
population-weighted mean, red = highest municipality; each arm scaled to its own extreme); black dots = the
stations used. Reads results/climate_municipality.tsv, results/climate_municipality_summary.tsv,
results/climate_stations_qc.tsv, results/climate_stations_recent.tsv and the IBGE meshes in cache/.
"""
import os
import sys

import numpy as np
import pandas as pd
from matplotlib.collections import PolyCollection
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "mortality"))
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "geo"))
import plot_style as ps  # noqa: E402
from mesh import load_mesh  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()
variables = sm.config["climate"]["stations"]["variables"]
if len(variables) != 4:
    raise ValueError(f"the 2 x 2 climate map needs exactly 4 climate variables, got {len(variables)}")
clim = pd.read_csv(sm.input.climate, sep="\t", dtype={"mun": str})
summ = pd.read_csv(sm.input.summary, sep="\t").set_index("variable")
qc = pd.read_csv(sm.input.qc, sep="\t", dtype={"station": str})
coords = pd.read_csv(sm.input.stations, sep="\t", dtype={"station": str})[["station", "lat", "lon"]].drop_duplicates()
codes, shapes, state_lines = load_mesh(sm.input.municipalities, sm.input.states)

# <figure name="climate_map_by_municipality">
cmap = LinearSegmentedColormap.from_list("div", ps.HEATMAP)
fig, axes = plt.subplots(2, 2, figsize=(12, 13.2))
for ax, (var, spec) in zip(axes.flat, variables.items()):
    v = clim[clim["variable"] == var].set_index("mun")["value"]
    br = summ.loc[var, "brazil"]
    norm = TwoSlopeNorm(vcenter=br, vmin=v.min(), vmax=v.max())
    polys, colours = [], []
    for code, rs in zip(codes, shapes):
        polys += rs
        colours += [cmap(norm(v[code]))] * len(rs)
    ax.add_collection(PolyCollection(polys, facecolors=colours, edgecolors="none"))
    ax.add_collection(PolyCollection(state_lines, facecolors="none", edgecolors="white", linewidths=0.5))
    used = qc[(qc["variable"] == var) & ~qc["excluded"]].merge(coords, on="station")
    ax.scatter(used["lon"], used["lat"], s=2.5, color=ps.TEXT, linewidths=0, zorder=3)
    ax.autoscale_view()
    ax.set_aspect(1 / np.cos(np.radians(15)))
    ax.axis("off")
    ps.title(ax, f"{spec['label']} ({spec['unit']})",
             f"Brazil {br:.1f} · municipalities {v.min():.1f} to {v.max():.1f} · {int(summ.loc[var, 'stations'])} stations"
             + (f" ({int(summ.loc[var, 'stations_excluded'])} excluded by quality control)"
                if summ.loc[var, "stations_excluded"] else ""))
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), ax=ax, orientation="horizontal",
                      fraction=0.045, pad=0.02, shrink=0.8)
    cb.set_ticks([v.min(), br, v.max()], labels=[f"{v.min():.1f}", f"Brazil {br:.1f}", f"{v.max():.1f}"])
    cb.ax.tick_params(labelsize=9, colors=ps.TEXT2, length=0)
    cb.outline.set_visible(False)
years = summ["years"].iloc[0].replace("-", "–")
fig.suptitle(f"Climate by municipality, Brazil, mean of {years} (INMET automatic stations)", x=0.02, ha="left",
             fontsize=14, fontweight="bold", color=ps.TEXT)
fig.text(0.02, 0.957, "Stations (dots) interpolated to each municipality's centroid (inverse distance) · white = "
         "Brazil's mean (municipalities weighted by population) · blue below, red above", fontsize=9.5,
         color=ps.TEXT2)
fig.tight_layout(rect=(0, 0, 1, 0.95), h_pad=3)
fig.savefig(sm.output[0], dpi=ps.DPI)
plt.close(fig)
# </figure>
