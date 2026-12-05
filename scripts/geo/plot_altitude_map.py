"""Map of Brazil coloured by the mean altitude of each municipality (Snakemake script).

Reads data/municipality_elevation.tsv (mean of the WorldClim 2.1 30-arc-second elevation cells whose centre is inside
the municipality; scripts/geo/elevation_by_municipality.py) and the IBGE meshes in cache/ (scripts/geo/mesh.py).
Fixed classes from config `maps.altitude_breaks` (m), one sequential ramp (ColorBrewer YlOrBr, light = low, dark =
high); thin black outline of the states and the country, no municipal borders. Municipal means smooth the relief:
peaks and valleys inside a municipality are averaged (the altitude SD of the physical layer measures that).
"""
import os
import sys

import numpy as np
import pandas as pd
from matplotlib.collections import PolyCollection
from matplotlib.patches import Patch

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "mortality"))
sys.path.insert(0, sm.scriptdir)
import plot_style as ps  # noqa: E402
from mesh import load_mesh  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()
elev = pd.read_csv(sm.input.elevation, sep="\t", dtype={"mun": str}).set_index("mun")["altitude_mean"]
codes, shapes, state_lines = load_mesh(sm.input.municipalities, sm.input.states)
breaks = [float(b) for b in sm.config["maps"]["altitude_breaks"]]

# <figure name="altitude_municipality_map">
RAMP = ["#ffffd4", "#fee391", "#fec44f", "#fe9929", "#ec7014", "#cc4c02", "#8c2d04"]   # ColorBrewer YlOrBr
NO_DATA = ps.HEATMAP_NA
if len(RAMP) != len(breaks) + 1:
    raise ValueError(f"{len(breaks) + 1} classes need {len(breaks) + 1} colours")
v = elev.reindex(codes)
colour = {c: (NO_DATA if np.isnan(x) else RAMP[np.digitize(x, breaks)]) for c, x in v.items()}
polys, colours = [], []
for code, rs in zip(codes, shapes):
    polys += rs
    colours += [colour[code]] * len(rs)
fig, ax = plt.subplots(figsize=(9, 9.6))
# edges in the fill colour close the hairline gaps between neighbours (no visible municipal border)
ax.add_collection(PolyCollection(polys, facecolors=colours, edgecolors=colours, linewidths=0.25))
# thin black outline of the states (their outer edges form the country border); no municipal borders
ax.add_collection(PolyCollection(state_lines, facecolors="none", edgecolors="black", linewidths=0.4))
ax.autoscale_view()
ax.set_aspect(1 / np.cos(np.radians(15)))
ax.axis("off")
top = v.idxmax()
ps.title(ax, "Mean altitude of each municipality, Brazil",
         f"{v.notna().sum():,} municipalities · median {v.median():.0f} m · 5th–95th percentile "
         f"{v.quantile(0.05):.0f}–{v.quantile(0.95):.0f} m · highest {v.max():,.0f} m")
labels = [f"< {breaks[0]:g}"] + [f"{a:g}–{b:g}" for a, b in zip(breaks, breaks[1:])] + [f"≥ {breaks[-1]:g}"]
counts = np.bincount(np.digitize(v.dropna().to_numpy(), breaks), minlength=len(RAMP))
ax.legend(handles=[Patch(facecolor=c, edgecolor="#bdbdbd", linewidth=0.4, label=f"{lab}  ({n:,})")
                   for c, lab, n in zip(RAMP, labels, counts)],
          title="Altitude (m) · municipalities", title_fontsize=9, loc="lower left", frameon=False, fontsize=8.5,
          labelcolor=ps.TEXT, handlelength=1.4)
fig.text(0.02, 0.015, "Source: WorldClim 2.1 elevation, 30 arc-seconds (SRTM-derived); mean of the ~1 km cells inside "
         "each municipality. IBGE municipality mesh.", fontsize=8, color=ps.TEXT2)
fig.tight_layout(rect=(0, 0.03, 1, 1))
fig.savefig(sm.output[0], dpi=ps.DPI)
plt.close(fig)
print(f"{v.notna().sum()} municipalities; class counts {dict(zip(labels, counts.tolist()))}; highest {top} "
      f"{v.max():.0f} m", file=sys.stderr)
# </figure>
