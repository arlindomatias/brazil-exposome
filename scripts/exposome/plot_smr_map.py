"""Maps of the SMR per municipality, one panel per cancer site (Snakemake script).

Two figures with the same layout (3 x 4 panels, config `asr.sites`, last slot holds the legend): raw SMR
(smr_municipality_map.png) and national empirical Bayes SMR (smr_municipality_map_eb.png). Fixed classes on a log
scale symmetric around 1 (config `smr_map.breaks`), diverging heatmap palette of plot_style (blue below the national
level, white around 1, red above). Reads results/smr_municipality.tsv, results/smr_summary.tsv, IBGE meshes.
"""
import os
import sys

import numpy as np
import pandas as pd
from matplotlib.collections import PolyCollection
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Patch

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "mortality"))
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "geo"))
import plot_style as ps  # noqa: E402
from mesh import load_mesh  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()
smr = pd.read_csv(sm.input.table, sep="\t", dtype={"mun": str})
summ = pd.read_csv(sm.input.summary, sep="\t").set_index("site")
sites = list(sm.config["asr"]["sites"])
breaks = [float(b) for b in sm.config["smr_map"]["breaks"]]
years = sm.config["exwas"]["years"]
codes, shapes, state_lines = load_mesh(sm.input.municipalities, sm.input.states)

# <figure name="smr_municipality_map">
n = len(breaks) + 1
cmap = LinearSegmentedColormap.from_list("div", ps.HEATMAP)
centre = int(np.searchsorted(breaks, 1.0))         # class that contains SMR 1 gets white
ramp = [cmap(0.5 + 0.5 * (k - centre) / max(centre, n - 1 - centre)) for k in range(n)]
labels = [f"< {breaks[0]:g}"] + [f"{a:g}–{b:g}" for a, b in zip(breaks, breaks[1:])] + [f"≥ {breaks[-1]:g}"]
for column, out, what in [("smr", sm.output.raw, "raw (observed ÷ expected)"),
                          ("smr_eb", sm.output.eb, "smoothed (empirical Bayes, national prior)")]:
    fig, axes = plt.subplots(3, 4, figsize=(18, 15.5))
    for ax, site in zip(axes.flat, sites):
        v = smr[smr["site"] == site].set_index("mun")[column]
        colour = dict(zip(v.index, [ramp[c] for c in np.digitize(v.to_numpy(), breaks)]))
        polys, colours = [], []
        for code, rs in zip(codes, shapes):
            polys += rs
            colours += [colour.get(code, ps.HEATMAP_NA)] * len(rs)
        ax.add_collection(PolyCollection(polys, facecolors=colours, edgecolors="none"))
        ax.add_collection(PolyCollection(state_lines, facecolors="none", edgecolors=ps.TEXT2, linewidths=0.3))
        ax.autoscale_view()
        ax.set_aspect(1 / np.cos(np.radians(15)))
        ax.axis("off")
        s = summ.loc[site]
        sub = (f"5th–95th percentile {s['smr_p5']:.2f}–{s['smr_p95']:.2f} · E < 5 in {100 * s['share_expected_below_5']:.0f}%"
               if column == "smr" else
               f"5th–95th percentile {s['smr_eb_p5']:.2f}–{s['smr_eb_p95']:.2f} · median weight {s['median_eb_weight']:.2f}")
        ps.title(ax, f"{site}", sub)
    for ax in axes.flat[len(sites):]:
        ax.axis("off")
    axes.flat[-1].legend(handles=[Patch(facecolor=c, label=lab) for c, lab in zip(ramp, labels)], loc="center",
                         frameon=False, fontsize=11, title="SMR (1 = national level)", title_fontsize=12,
                         labelcolor=ps.TEXT)
    fig.suptitle(f"Cancer mortality by municipality: standardised mortality ratio, {years[0]}–{years[1]}, {what}",
                 x=0.02, y=0.99, ha="left", fontsize=15, fontweight="bold", color=ps.TEXT)
    fig.text(0.02, 0.958, "Expected deaths from national sex × age rates of the same period (indirect "
             "standardisation) · classes on a log scale, symmetric around 1 · breast, cervix: women; prostate: men",
             fontsize=10, color=ps.TEXT2)
    fig.tight_layout(rect=(0, 0, 1, 0.945), h_pad=2.5)
    fig.savefig(out, dpi=ps.DPI)
    plt.close(fig)
# </figure>
