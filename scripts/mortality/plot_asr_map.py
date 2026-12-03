"""Side-by-side choropleth maps of the age-standardised cancer death rate per municipality (Snakemake script).

Reads results/asr_municipality.tsv and the IBGE GeoJSON meshes in cache/. Polygons are drawn with
matplotlib (no GIS dependency) in longitude/latitude, with the aspect ratio set for Brazil's mean latitude.
The value drawn is config `map.value` (asr_eb = empirical Bayes smoothed rate; asr = raw rate). Colour:
one-hue sequential ramp in fixed classes (config `map.breaks`), the same for every year. For the raw rate,
municipalities with no cancer death in the year are grey; the smoothed rate is never 0.
"""
import json
import sys

import numpy as np
import pandas as pd
from matplotlib.collections import PolyCollection
from matplotlib.patches import Patch

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.scriptdir)
import plot_style as ps  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()


def rings(geom):
    """Outer rings of a GeoJSON Polygon/MultiPolygon (holes are left out: no municipality has an enclave
    that matters at this scale)."""
    polys = [geom["coordinates"]] if geom["type"] == "Polygon" else geom["coordinates"]
    return [np.asarray(p[0]) for p in polys]


mun = json.load(open(sm.input.municipalities))["features"]
states = json.load(open(sm.input.states))["features"]
asr = pd.read_csv(sm.input.asr, sep="\t", dtype={"mun": str})
years = sorted(asr["year"].unique())

# <figure name="asr_municipality_map">
# Sequential blue ramp (validated palette, steps 100 -> 700), one colour per class; grey = no death
BREAKS = sm.config["map"]["breaks"]
RAMP = ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"][:len(BREAKS) + 1]
NO_DEATH = "#e6e6e6"
labels = ([f"< {BREAKS[0]}"] + [f"{a}–{b}" for a, b in zip(BREAKS[:-1], BREAKS[1:])] + [f"≥ {BREAKS[-1]}"])

VALUE = sm.config["map"]["value"]
codes = [f["properties"]["codarea"][:6] for f in mun]
shapes = [rings(f["geometry"]) for f in mun]
state_lines = [r for f in states for r in rings(f["geometry"])]
fig, axes = plt.subplots(1, len(years), figsize=(14, 7.4))
for ax, year in zip(axes, years):
    a = asr[asr["year"] == year].set_index("mun")
    polys, colours = [], []
    for code, rs in zip(codes, shapes):
        r = a.loc[code]
        c = (NO_DEATH if VALUE == "asr" and r["deaths"] == 0
             else RAMP[int(np.searchsorted(BREAKS, r[VALUE], side="right"))])
        polys += rs
        colours += [c] * len(rs)
    ax.add_collection(PolyCollection(polys, facecolors=colours, edgecolors="none"))
    ax.add_collection(PolyCollection(state_lines, facecolors="none", edgecolors="white", linewidths=0.6))
    ax.autoscale_view()
    ax.set_aspect(1 / np.cos(np.radians(15)))
    ax.axis("off")
    n0, nsmall = int((a["deaths"] == 0).sum()), int((a["deaths"] < 5).sum())
    ax.set_title(f"{year}", fontsize=16, loc="left", color=ps.TEXT, pad=20)
    ax.text(0, 1.0, f"Median {a[VALUE].median():.1f} per 100,000 · {nsmall:,} of {len(a):,} municipalities "
            f"with < 5 deaths", transform=ax.transAxes, fontsize=9, color=ps.TEXT2, va="bottom")
missing = set(codes) - set(asr["mun"])
if missing:
    raise ValueError(f"{len(missing)} municipalities of the mesh have no rate")
handles = [Patch(facecolor=c, label=l) for c, l in zip(RAMP, labels)]
if VALUE == "asr":
    handles.append(Patch(facecolor=NO_DEATH, label="No cancer death"))
fig.legend(handles=handles, loc="lower center", ncol=len(handles), frameon=False, fontsize=9.5,
           labelcolor=ps.TEXT, title="Age-standardised cancer deaths per 100,000 (both sexes" +
           (", empirical Bayes smoothed)" if VALUE == "asr_eb" else ")"),
           title_fontproperties={"size": 10}, handlelength=1.6, bbox_to_anchor=(0.5, 0.0))
fig.suptitle("Age-standardised cancer death rate by municipality of residence, Brazil",
             x=0.02, ha="left", fontsize=14, fontweight="bold", color=ps.TEXT)
fig.text(0.02, 0.925, "Underlying cause ICD-10 C00–C97 · Segi–Doll world standard · one year of deaths per map · "
         + ("empirical Bayes, shrunk towards the state rate" if VALUE == "asr_eb" else "DATASUS SIM, POPSVS, IBGE"), fontsize=9.5, color=ps.TEXT2)
fig.tight_layout(rect=(0, 0.07, 1, 0.9))
fig.savefig(sm.output[0], dpi=200)
plt.close(fig)
# </figure>
