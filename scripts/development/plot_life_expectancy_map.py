"""Map of life expectancy at birth per municipality, one map per census year (Snakemake script).

Same layout as income_municipality_map (plot_asr_income.py): maps side by side, legend at the bottom. Classes
are fixed (config `life_expectancy.breaks`) and the same in every map, so the change between years shows;
grey = no value (municipality created after the census). Reads data/life_expectancy_municipality.tsv,
results/life_expectancy_summary.tsv and the IBGE meshes in cache/.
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
cfg = sm.config["life_expectancy"]
breaks = [float(b) for b in cfg["breaks"]]
le = pd.read_csv(sm.input.municipality, sep="\t", dtype={"mun": str})
summ = pd.read_csv(sm.input.summary, sep="\t").set_index("year")
codes, shapes, state_lines = load_mesh(sm.input.municipalities, sm.input.states)

# <figure name="life_expectancy_municipality_map">
# Sequential blue-green ramp (ColorBrewer BuGn, light end dropped so it stays distinct from the grey of no data)
RAMP = ["#ccece6", "#99d8c9", "#66c2a4", "#41ae76", "#238b45", "#005824"]
if len(RAMP) != len(breaks) + 1:
    raise ValueError(f"{len(breaks) + 1} classes need {len(breaks) + 1} colours")
NO_DATA = "#e6e6e6"
labels = [f"< {breaks[0]:g}"] + [f"{a:g}–{b:g}" for a, b in zip(breaks, breaks[1:])] + [f"≥ {breaks[-1]:g}"]
years = sorted(le["year"].unique())
fig, axes = plt.subplots(1, len(years), figsize=(14, 7.4))
for ax, year in zip(axes, years):
    a = le[le["year"] == year].set_index("mun")["life_expectancy"]
    cls = np.digitize(a.to_numpy(), breaks)
    colour = dict(zip(a.index, [RAMP[c] for c in cls]))
    polys, colours = [], []
    for code, rs in zip(codes, shapes):
        polys += rs
        colours += [colour.get(code, NO_DATA)] * len(rs)
    ax.add_collection(PolyCollection(polys, facecolors=colours, edgecolors="none"))
    ax.add_collection(PolyCollection(state_lines, facecolors="none", edgecolors="white", linewidths=0.6))
    ax.autoscale_view()
    ax.set_aspect(1 / np.cos(np.radians(15)))
    ax.axis("off")
    s = summ.loc[year]
    ax.set_title(f"Census {year}", fontsize=16, loc="left", color=ps.TEXT, pad=20)
    ax.text(0, 1.0, f"Brazil {s['brazil']:.1f} years · municipal median {s['median']:.1f} "
            f"(5th–95th percentile {s['p5']:.1f}–{s['p95']:.1f})", transform=ax.transAxes, fontsize=9,
            color=ps.TEXT2, va="bottom")
handles = ([Patch(facecolor=c, label=lab) for c, lab in zip(RAMP, labels)]
           + [Patch(facecolor=NO_DATA, label="No data")])
fig.legend(handles=handles, loc="lower center", ncol=len(handles), frameon=False, fontsize=9.5, labelcolor=ps.TEXT,
           title="Life expectancy at birth (years)", title_fontproperties={"size": 10}, handlelength=1.6,
           bbox_to_anchor=(0.5, 0.0))
fig.suptitle("Life expectancy at birth by municipality, Brazil", x=0.02, ha="left", fontsize=14,
             fontweight="bold", color=ps.TEXT)
fig.text(0.02, 0.925, "Atlas do Desenvolvimento Humano (PNUD/IPEA/FJP), census estimates · the latest municipal "
         f"values are for {max(years)}: no Census 2022 update yet · grey = municipality created later",
         fontsize=9.5, color=ps.TEXT2)
fig.tight_layout(rect=(0, 0.07, 1, 0.9))
fig.savefig(sm.output[0], dpi=ps.DPI)
plt.close(fig)
# </figure>
