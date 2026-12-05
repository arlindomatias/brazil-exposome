"""Map of Brazil coloured by the mean altitude of each municipality (Snakemake script).

Reads data/municipality_elevation.tsv (mean of the WorldClim 2.1 30-arc-second elevation cells whose centre is inside
the municipality; scripts/geo/elevation_by_municipality.py) and the IBGE meshes in cache/ (scripts/geo/mesh.py).
Fixed classes from config `maps.altitude_breaks` (m), one sequential ramp (ColorBrewer YlOrBr, light = low, dark =
high); thin white municipal borders, thin black outline of the states and the country; latitude and longitude
lines every config `maps.graticule_step` degrees. Municipal means smooth the relief: peaks and valleys inside a
municipality are averaged (the altitude SD of the physical layer measures that).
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
# thin white municipal borders (user request 2026-12-05), under the black state outline
ax.add_collection(PolyCollection(polys, facecolors=colours, edgecolors="white", linewidths=0.04))
# thin black outline of the states (their outer edges form the country border); no municipal borders
ax.add_collection(PolyCollection(state_lines, facecolors="none", edgecolors="black", linewidths=0.25))
ax.autoscale_view()
ax.set_aspect(1 / np.cos(np.radians(15)))
# graticule: latitude and longitude lines every `maps.graticule_step` degrees, thin dashed grey over the map
step = float(sm.config["maps"]["graticule_step"])
x0, x1 = ax.get_xlim()
y0, y1 = ax.get_ylim()
ax.set_xticks(np.arange(np.ceil(x0 / step) * step, x1, step))
ax.set_yticks(np.arange(np.ceil(y0 / step) * step, y1, step))
ax.xaxis.set_major_formatter(lambda v, _: f"{abs(v):g}°{'W' if v < 0 else 'E' if v > 0 else ''}")
ax.yaxis.set_major_formatter(lambda v, _: f"{abs(v):g}°{'S' if v < 0 else 'N' if v > 0 else ''}")
ax.grid(True, axis="both", color=ps.TEXT2, linewidth=0.3, linestyle=(0, (4, 3)), alpha=0.6)
ax.set_axisbelow(False)
ax.tick_params(length=0, labelsize=8, labelcolor=ps.TEXT2)
for side in ax.spines.values():
    side.set_visible(False)
top = v.idxmax()
ps.title(ax, "Mean altitude of each municipality, Brazil",
         f"{v.notna().sum():,} municipalities · median {v.median():.0f} m · 5th–95th percentile "
         f"{v.quantile(0.05):.0f}–{v.quantile(0.95):.0f} m · highest {v.max():,.0f} m")
labels = [f"< {breaks[0]:g}"] + [f"{a:g}–{b:g}" for a, b in zip(breaks, breaks[1:])] + [f"≥ {breaks[-1]:g}"]
counts = np.bincount(np.digitize(v.dropna().to_numpy(), breaks), minlength=len(RAMP))
ax.legend(handles=[Patch(facecolor=c, edgecolor="#bdbdbd", linewidth=0.4, label=f"{lab}  ({n:,})")
                   for c, lab, n in zip(RAMP, labels, counts)],
          title="Altitude (m) · municipalities", title_fontsize=9, loc="lower left", fontsize=8.5,
          frameon=True, facecolor="white", edgecolor="none", framealpha=1,   # hides the graticule behind it
          labelcolor=ps.TEXT, handlelength=1.4)
fig.text(0.02, 0.015, "Source: WorldClim 2.1 elevation, 30 arc-seconds (SRTM-derived); mean of the ~1 km cells inside "
         "each municipality. IBGE municipality mesh.", fontsize=8, color=ps.TEXT2)
fig.tight_layout(rect=(0, 0.03, 1, 1))
fig.savefig(sm.output[0], dpi=ps.DPI)
plt.close(fig)
print(f"{v.notna().sum()} municipalities; class counts {dict(zip(labels, counts.tolist()))}; highest {top} "
      f"{v.max():.0f} m", file=sys.stderr)
# </figure>
