"""Sankey diagram: sex -> cancer site -> immediate cause of death (Snakemake script).

Reads results/sex_site_immediate_cause.tsv. Three columns of stacked nodes (height = deaths): sex (left),
cancer site (centre; the top sites in the order and colours of the site figure, then "Other sites" in grey),
immediate cause group (right; config order, then "Other causes"). Ribbons are coloured by site, so each site
can be followed from sex to immediate cause. Drawn with matplotlib (cubic Bezier ribbons), no Sankey library.
"""
import os
import sys

import numpy as np
import pandas as pd
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.path import Path

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.scriptdir)
import plot_style as ps  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()
d = pd.read_csv(sm.input.table, sep="\t")
years = d["years"].iloc[0].replace("-", "–")
total = d["deaths"].sum()

# <figure name="sankey_sex_site_cause">
OTHER_GREY = "#b4b4b4"
sexes = ["male", "female"]
SEX_LABEL = {"male": "Men", "female": "Women"}
# sites in the order (and palette slots) of the site figure: site_rank = rank by deaths over the whole period
sites = d.drop_duplicates("site").sort_values("site_rank")["site"].tolist()
SITE_COLOUR = {s: ps.PALETTE[i] for i, s in enumerate(sites) if s != "Other sites"} | {"Other sites": OTHER_GREY}
causes = list(sm.config["immediate_cause"]["groups"]) + ["Other causes"]
causes = [c for c in causes if c in set(d["immediate_cause"])]

columns = [sexes, sites, causes]
keys = ["sex", "site", "immediate_cause"]
X = [0.0, 1.0, 2.0]
W = 0.035          # node width
GAP = 0.012        # gap between nodes (fraction of the height)
n_max = max(len(c) for c in columns)
scale = (1 - GAP * (n_max - 1)) / total

# node positions (top -> bottom), each column centred vertically
nodes = {}
for col, (names, key) in enumerate(zip(columns, keys)):
    sizes = [d.loc[d[key] == n, "deaths"].sum() * scale for n in names]
    height = sum(sizes) + GAP * (len(names) - 1)
    y = 1 - (1 - height) / 2
    for n, h in zip(names, sizes):
        nodes[(col, n)] = [y, y - h]          # top, bottom
        y -= h + GAP

# ribbons: sex -> site, site -> cause; at each node, outgoing ribbons follow the order of the next column and
# incoming ribbons the order of the previous column
fig, ax = plt.subplots(figsize=(13, 9.5))
cursor_out = {k: v[0] for k, v in nodes.items()}


def ribbon(x0, y0t, y0b, x1, y1t, y1b, colour):
    xm = (x0 + x1) / 2
    verts = [(x0, y0t), (xm, y0t), (xm, y1t), (x1, y1t), (x1, y1b), (xm, y1b), (xm, y0b), (x0, y0b), (x0, y0t)]
    codes = [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.LINETO, Path.CURVE4, Path.CURVE4,
             Path.CURVE4, Path.CLOSEPOLY]
    ax.add_patch(PathPatch(Path(verts, codes), facecolor=colour, edgecolor="none", alpha=0.45,
                           zorder=1 if colour == OTHER_GREY else 2))   # grey ribbons under the coloured ones


for (c0, src_names, k0), (c1, dst_names, k1) in [((0, sexes, "sex"), (1, sites, "site")),
                                                  ((1, sites, "site"), (2, causes, "immediate_cause"))]:
    flows = d.groupby([k0, k1])["deaths"].sum()
    for src in src_names:
        for dst in dst_names:
            if (src, dst) not in flows.index:
                continue
            h = flows[(src, dst)] * scale
            y0t = cursor_out[(c0, src)]
            cursor_out[(c0, src)] -= h
            prev = sum(flows.get((s2, dst), 0) for s2 in src_names[:src_names.index(src)]) * scale
            y1t = nodes[(c1, dst)][0] - prev
            colour = SITE_COLOUR[dst] if k1 == "site" else SITE_COLOUR[src]
            ribbon(X[c0] + W / 2, y0t, y0t - h, X[c1] - W / 2, y1t, y1t - h, colour)

# nodes and labels
for (col, n), (yt, yb) in nodes.items():
    colour = SITE_COLOUR.get(n, ps.TEXT) if col == 1 else ps.TEXT2
    ax.add_patch(Rectangle((X[col] - W / 2, yb), W, yt - yb, facecolor=colour, edgecolor="none", zorder=3))
    key = keys[col]
    deaths = d.loc[d[key] == n, "deaths"].sum()
    label = SEX_LABEL.get(n, n)
    text = f"{label}\n{deaths:,} · {100 * deaths / total:.1f}%"
    ym = (yt + yb) / 2
    if col == 0:
        ax.text(X[col] - W, ym, text, ha="right", va="center", fontsize=10, color=ps.TEXT)
    elif col == 2:
        ax.text(X[col] + W, ym, text, ha="left", va="center", fontsize=9, color=ps.TEXT)
    else:
        ax.text(X[col] + W * 0.8, ym, f"{label} · {100 * deaths / total:.1f}%", ha="left", va="center", fontsize=8.5,
                color=ps.TEXT, bbox=dict(facecolor="white", alpha=0.75, edgecolor="none", pad=1), zorder=4)
for col, title in enumerate(["Sex", "Cancer site (underlying cause)", "Immediate cause of death (line A)"]):
    ax.text(X[col], 1.02, title, ha="center", va="bottom", fontsize=11, fontweight="bold", color=ps.TEXT)
ax.set_xlim(-0.45, 2.75)
ax.set_ylim(-0.01, 1.06)
ax.axis("off")
fig.suptitle(f"Cancer deaths by sex, cancer site and immediate cause of death, Brazil, {years}", x=0.02, ha="left",
             fontsize=14, fontweight="bold", color=ps.TEXT)
fig.text(0.02, 0.935, f"{total:,} deaths with known sex and a filled line A · ribbon width = deaths · colour = "
         "cancer site · immediate cause = first code of line A of the death certificate", fontsize=9.5, color=ps.TEXT2)
fig.tight_layout(rect=(0, 0, 1, 0.93))
fig.savefig(sm.output[0], dpi=ps.DPI)
plt.close(fig)
# </figure>
