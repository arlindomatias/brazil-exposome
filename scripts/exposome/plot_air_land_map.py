"""Maps of the new exposome layers per municipality: PM2.5 and MapBiomas land cover (Snakemake script).

2 x 3 maps: mean satellite PM2.5 over config `pm25.years` (YlOrRd ramp) and the share of the municipality's area
in five land cover groups in `exposome.matrix_year` (BuGn ramp, same classes for every land cover panel). Fixed
class breaks from config `exposome_maps` (fixed, not quantiles, so the land cover panels can be compared).
Reads data/municipality_pm25.tsv, data/municipality_land_cover.tsv and the IBGE meshes in cache/.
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
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "geo"))
import plot_style as ps  # noqa: E402
from mesh import load_mesh  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()
cfg = sm.config["exposome_maps"]
year = int(sm.config["exposome"]["matrix_year"])
pm_years = sm.config["pm25"]["years"]
pm = pd.read_csv(sm.input.pm25, sep="\t", dtype={"mun": str}).groupby("mun")["pm25"].mean()
lc = pd.read_csv(sm.input.land_cover, sep="\t", dtype={"mun": str})
lc = lc[lc["year"] == year]
groups = sm.config["land_cover"]["groups"]
codes, shapes, state_lines = load_mesh(sm.input.municipalities, sm.input.states)

# <figure name="air_land_cover_map">
PM_RAMP = ["#ffffb2", "#fed976", "#feb24c", "#fd8d3c", "#f03b20", "#bd0026"]      # ColorBrewer YlOrRd
LAND_RAMP = ["#edf8fb", "#ccece6", "#99d8c9", "#66c2a4", "#2ca25f", "#006d2c"]    # ColorBrewer BuGn
NO_DATA = "#d9d9d9"
panels = [("pm25", f"PM2.5, mean {pm_years[0]}–{pm_years[-1]} (µg/m³)", pm, cfg["pm25_breaks"], PM_RAMP)]
for var in cfg["land_cover"]:
    s = lc[lc["variable"] == var].set_index("mun")["value"]
    panels.append((var, f"{groups[var]['label'].split(' (')[0]}, {year} (% of area)", s, cfg["land_breaks"], LAND_RAMP))
fig, axes = plt.subplots(2, 3, figsize=(16, 13))
for ax, (var, title, v, breaks, ramp) in zip(axes.flat, panels):
    breaks = [float(b) for b in breaks]
    if len(ramp) != len(breaks) + 1:
        raise ValueError(f"{var}: {len(breaks) + 1} classes need {len(breaks) + 1} colours")
    colour = dict(zip(v.index, [ramp[c] for c in np.digitize(v.to_numpy(), breaks)]))
    polys, colours = [], []
    for code, rs in zip(codes, shapes):
        polys += rs
        colours += [colour.get(code, NO_DATA)] * len(rs)
    ax.add_collection(PolyCollection(polys, facecolors=colours, edgecolors="none"))
    ax.add_collection(PolyCollection(state_lines, facecolors="none", edgecolors="white", linewidths=0.5))
    ax.autoscale_view()
    ax.set_aspect(1 / np.cos(np.radians(15)))
    ax.axis("off")
    vv = v.reindex(codes)
    ps.title(ax, title, f"municipal median {vv.median():.1f} · 5th–95th percentile {vv.quantile(0.05):.1f}–"
             f"{vv.quantile(0.95):.1f} · max {vv.max():.1f}")
    labels = [f"< {breaks[0]:g}"] + [f"{a:g}–{b:g}" for a, b in zip(breaks, breaks[1:])] + [f"≥ {breaks[-1]:g}"]
    ax.legend(handles=[Patch(facecolor=c, label=lab) for c, lab in zip(ramp, labels)], loc="upper center",
              bbox_to_anchor=(0.5, 0.0), ncol=len(labels), frameon=False, fontsize=8, handlelength=1.2,
              columnspacing=0.8, labelcolor=ps.TEXT)
    print(f"{var}: missing {int(vv.isna().sum())}", file=sys.stderr)
fig.suptitle("New exposome layers by municipality: air pollution and land use, Brazil", x=0.02, ha="left",
             fontsize=14, fontweight="bold", color=ps.TEXT)
fig.text(0.02, 0.957, "PM2.5: satellite-derived annual means (ACAG/WashU SatPM V6.GL.03, 0.01°), cells inside each "
         "municipality · land cover: MapBiomas Collection 11 (30 m) · grey = no data", fontsize=9.5, color=ps.TEXT2)
fig.tight_layout(rect=(0, 0.01, 1, 0.95), h_pad=4)
fig.savefig(sm.output[0], dpi=ps.DPI)
plt.close(fig)
# </figure>
