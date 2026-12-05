"""Grid of municipal maps: census years (rows) x exposome variables (columns) (Snakemake script).

Config `maps.grids.<grid>` (the `grid` wildcard): `layer` (default layer: results/layer_<layer>.tsv and its
dictionary), `years` (rows), `rows` (row label: `window` = the climate window from the dictionary note, or `year`),
`title`, `note`, and `variables` (columns). A column is either a variable name of the default layer or a mapping:
- `variable` (+ optional `layer`, `scale: log`, `weight: area`): continuous column. Same palette as the cancer
  project's INMET climate figure (diverging heatmap palette of plot_style). One scale per column, shared by its rows
  so the census years compare directly: blue = lowest municipality in any row, white = Brazil's mean over all rows,
  red = highest; each arm scaled to its own extreme. Brazil's mean weights municipalities by their population in each
  census year (data/population_municipality_sex_age.tsv.gz), or by their official area with `weight: area` (for a
  per-km² variable this is Brazil's own value: total / total area; data/municipality_area.tsv). `scale: log` colours
  log10 of the value (for very skewed positive variables such as density); ticks stay in the original units.
- `predominant` (list of share columns, + optional `layer`, `label`, `labels`): categorical column; each municipality
  takes the colour of the column with the largest share, colours in the fixed order of plot_style.PALETTE (list
  order); a legend with the counts replaces the colour bar.
- `quantiles: k` (+ optional `zero_class`, `zero_label`) on a `variable` column: k quantile classes with cut points
  pooled over the rows (scripts/exposome/grid_classes.py), zeros as a class of their own with `zero_class`; one
  sequential hue (ColorBrewer Blues), a legend with the class limits replaces the colour bar.
- `label` on any column: a shorter title than the dictionary label.
Each panel prints that year's Brazil mean and range (continuous), the Brazil mean and count per class (classed) or the
count per category. A row whose year has no value for a column gets a grey "not available" panel. Municipalities
without a value are grey (plot_style.HEATMAP_NA) and left out of the means and the range. Outlines from scripts/geo/outline.py
(no municipal borders, white states, thin black country outline).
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
sys.path.insert(0, sm.scriptdir)
import plot_style as ps  # noqa: E402
from mesh import load_mesh  # noqa: E402
import outline  # noqa: E402
import grid_classes  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()
cfg = sm.config["maps"]["grids"][sm.wildcards.grid]
years = [int(y) for y in cfg["years"]]
columns = [c if isinstance(c, dict) else {"variable": c} for c in cfg["variables"]]
for c in columns:
    c.setdefault("layer", cfg["layer"])
layer_files = {os.path.basename(f)[len("layer_"):-len(".tsv")]: f for f in sm.input.layers}
dict_files = {os.path.basename(f)[len("layer_"):-len("_variables.tsv")]: f for f in sm.input.dictionaries}
layers = {name: pd.read_csv(f, sep="\t", dtype={"mun": str}) for name, f in layer_files.items()}
meta = pd.concat([pd.read_csv(f, sep="\t") for f in dict_files.values()])
labels = meta.drop_duplicates("variable").set_index("variable")["label"]
pop = pd.read_csv(sm.input.population, sep="\t", dtype={"mun": str}, usecols=["mun", "year", "population"])
pop = pop[pop["year"].isin(years)].groupby(["year", "mun"])["population"].sum()
area = pd.read_csv(sm.input.area, sep="\t", dtype={"mun": str}).set_index("mun")["area_km2"]
codes, shapes, state_lines = load_mesh(sm.input.municipalities, sm.input.states)


def column_values(c, y):
    """Values of column `c` in census year `y`, indexed by the mesh codes (category names for `predominant`)."""
    t = layers[c["layer"]]
    t = t[t["year"] == y].set_index("mun").reindex(codes)
    if "predominant" in c:
        shares = t[c["predominant"]]
        complete = shares.notna().all(axis=1)
        out = pd.Series(np.nan, index=shares.index, dtype=object)
        out[complete] = shares[complete].idxmax(axis=1)   # ties: the first column in the list
        return out
    return t[c["variable"]]


for c in columns:
    needed = c["predominant"] if "predominant" in c else [c["variable"]]
    missing = set(needed) - set(layers[c["layer"]].columns)
    if missing:
        raise ValueError(f"not in layer {c['layer']}: {sorted(missing)}")
values = {(y, j): column_values(c, y) for y in years for j, c in enumerate(columns)}
raw = dict(values)   # numeric values, kept for the panel text of classed columns
for j, c in enumerate(columns):   # quantile classes: cut points pooled over the rows (grid_classes.py)
    if "quantiles" in c:
        zc, zl = bool(c.get("zero_class")), c.get("zero_label", "0")
        c["cuts"] = grid_classes.cut_points([values[y, j] for y in years], int(c["quantiles"]), zc)
        c["classes"] = grid_classes.labels(c["cuts"], zc, zl)
        for y in years:
            values[y, j] = grid_classes.classify(raw[y, j], c["cuts"], zc, zl)
        print(f"{c['variable']}: cut points {np.round(c['cuts'], 3).tolist()}", file=sys.stderr)
weights = {}
for y in years:
    w = pop.loc[y].reindex(codes)
    if w.isna().any() or area.reindex(codes).isna().any():
        raise ValueError(f"{y}: mesh municipalities without population or area")
    weights[y, "population"], weights[y, "area"] = w, area.reindex(codes)
row_label = {}
for y in years:
    if cfg["rows"] == "window":
        first = next(c["variable"] for c in columns if "variable" in c)
        note = meta[(meta["year"] == y) & (meta["variable"] == first)]["note"].iloc[0]
        row_label[y] = note.split(";")[0].replace("Mean of ", "").replace("-", "–")
    else:
        row_label[y] = str(y)


def wmean(v, w):
    ok = v.notna()
    return float(np.average(v[ok], weights=w[ok]))


def number(x):
    return f"{x:,.0f}" if abs(x) >= 100 else f"{x:.1f}" if abs(x) >= 1 or x == 0 else f"{x:.2f}"


# <figure name="grid_municipality_map">
SEQUENTIAL = ["#eff3ff", "#c6dbef", "#9ecae1", "#6baed6", "#3182bd", "#08519c"]   # ColorBrewer Blues, 6 steps
cmap = LinearSegmentedColormap.from_list("div", ps.HEATMAP)
H = 4.6 * len(years) + 1.2   # figure height (in); header, colour bars and legends are placed in inches
fig, axes = plt.subplots(len(years), len(columns), figsize=(4.3 * len(columns), H))
axes = np.atleast_2d(axes)
fig.subplots_adjust(left=0.04, right=0.99, top=1 - 1.575 / H, bottom=1.125 / H, wspace=0.03, hspace=0.06)
border, any_missing = None, False
for j, c in enumerate(columns):
    categorical = "predominant" in c or "quantiles" in c
    classed = "quantiles" in c
    if classed:   # ordered classes: one sequential hue, light to dark (zero class the lightest)
        cats = c["classes"]
        if len(cats) > len(SEQUENTIAL):
            raise ValueError(f"{len(cats)} classes, the sequential ramp has {len(SEQUENTIAL)} steps")
        cat_colour = dict(zip(cats, SEQUENTIAL[len(SEQUENTIAL) - len(cats):]))
        cat_label = {k: k for k in cats}
        title = f"{c.get('label', labels[c['variable']])}, {'quintiles' if int(c['quantiles']) == 5 else 'quantile classes'}"
    elif categorical:
        cats = list(c["predominant"])
        if len(cats) > len(ps.PALETTE):
            raise ValueError(f"{len(cats)} categories, the categorical palette has {len(ps.PALETTE)} slots")
        cat_colour = dict(zip(cats, ps.PALETTE))
        cat_label = {k: c.get("labels", {}).get(k, labels.get(k, k)) for k in cats}
        title = c.get("label", "Predominant category")
    else:
        log = c.get("scale") == "log"
        wkey = c.get("weight", "population")
        allv = pd.concat([values[y, j] for y in years])
        if allv.isna().all():
            raise ValueError(f"{c['variable']} has no value in any of {years}")
        if log and (allv <= 0).any():
            raise ValueError(f"{c['variable']}: log scale needs positive values")
        centre = wmean(allv, pd.concat([weights[y, wkey] for y in years]))
        lo, hi = allv.min(), allv.max()
        tf = np.log10 if log else (lambda x: x)
        norm = TwoSlopeNorm(vcenter=tf(centre), vmin=tf(lo), vmax=tf(hi))
        title = c.get("label", labels[c["variable"]]) + (", log scale" if log else "")
    for i, y in enumerate(years):
        ax, v = axes[i, j], values[y, j]
        empty = bool(v.isna().all())   # variable not available in this census year: grey panel with a note
        polys, colours = [], []
        for code, rs in zip(codes, shapes):
            x = v[code]
            polys += rs
            if pd.isna(x):
                colours += [ps.HEATMAP_NA] * len(rs)
            else:
                colours += [cat_colour[x] if categorical else cmap(norm(tf(x)))] * len(rs)
        border = outline.draw(ax, polys, colours, state_lines, border)
        ax.autoscale_view()
        ax.set_aspect(1 / np.cos(np.radians(15)))
        ax.axis("off")
        n_na = int(v.isna().sum())
        any_missing |= n_na > 0
        if empty:
            ax.text(0.5, 0.5, f"not available in {y}", transform=ax.transAxes, ha="center", va="center",
                    fontsize=11, color=ps.TEXT, fontweight="bold")
            text, n_na = "", 0
            print(f"{y} column {j + 1}: not available", file=sys.stderr)
        elif classed:
            counts = v.value_counts()
            br = wmean(raw[y, j], weights[y, c.get("weight", "population")])
            text = f"Brazil {number(br)}\n" + "\n".join(f"{k.split(' ')[0]} {counts.get(k, 0):,}" for k in cats)
            print(f"{y} {c['variable']} classes: {counts.reindex(cats).fillna(0).astype(int).to_dict()}, "
                  f"Brazil {br:.2f}", file=sys.stderr)
        elif categorical:
            counts = v.value_counts()
            text = "\n".join(f"{cat_label[k]} {counts.get(k, 0):,}" for k in cats if counts.get(k, 0))
            print(f"{y} predominant: {counts.to_dict()}, missing {n_na}", file=sys.stderr)
        else:
            br = wmean(v, weights[y, wkey])
            text = f"Brazil {number(br)}\n{number(v.min())} to {number(v.max())}"
            print(f"{y} {c['variable']}: Brazil {br:.2f}, min {v.min():.2f} ({v.idxmin()}), max {v.max():.2f} "
                  f"({v.idxmax()}), missing {n_na}", file=sys.stderr)
        ax.text(0.02, 0.02, text + (f"\n{n_na:,} without value" if n_na else ""), transform=ax.transAxes,
                fontsize=8.5, color=ps.TEXT2, va="bottom")
        if i == 0:
            ax.set_title(textwrap.fill(title, 40), fontsize=11, fontweight="bold", color=ps.TEXT, pad=10, loc="left")
        if j == 0:
            ax.text(-0.04, 0.5, row_label[y], transform=ax.transAxes, rotation=90, ha="right", va="center",
                    fontsize=12, fontweight="bold", color=ps.TEXT)
    pos = axes[-1, j].get_position()   # colour bar or legend in its own space under the column
    if categorical:
        present = [k for k in cats if any((values[y, j] == k).any() for y in years)]
        fig.legend(handles=[Patch(facecolor=cat_colour[k], label=cat_label[k]) for k in present],
                   loc="upper center", bbox_to_anchor=(pos.x0 + pos.width / 2, pos.y0 - 0.18 / H),
                   ncol=2 if classed else min(3, len(present)), frameon=False, fontsize=9, labelcolor=ps.TEXT, handlelength=1.2,
                   columnspacing=1.0)
    else:
        cax = fig.add_axes([pos.x0 + 0.1 * pos.width, pos.y0 - 0.45 / H, 0.8 * pos.width, 0.165 / H])
        cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal")
        cb.set_ticks([tf(lo), tf(centre), tf(hi)], labels=[number(lo), f"Brazil {number(centre)}", number(hi)])
        cb.ax.tick_params(labelsize=9, colors=ps.TEXT2, length=0)
        cb.outline.set_visible(False)
        print(f"{c['variable']}: scale {lo:.2f} – centre {centre:.2f} ({wkey}-weighted) – {hi:.2f}"
              + (" (log)" if log else ""), file=sys.stderr)
if any_missing:
    fig.legend(handles=[Patch(facecolor=ps.HEATMAP_NA, label="no value")], loc="lower left",
               bbox_to_anchor=(0.01, 0.075 / H), frameon=False, fontsize=9, labelcolor=ps.TEXT2)
fig.suptitle(cfg["title"], x=0.02, y=1 - 0.15 / H, ha="left", fontsize=15, fontweight="bold", color=ps.TEXT)
continuous = [c for c in columns if "quantiles" not in c and "predominant" not in c]
by_area = any(c.get("weight") == "area" for c in continuous)
parts = [" ".join(cfg["note"].split())]
if continuous:
    parts.append(f"one colour scale per continuous column: white = Brazil's mean over the {len(years)} rows "
                 "(municipalities weighted by population"
                 + ("; by official area for shares or densities of the territory, i.e. Brazil's own value" if by_area
                    else "") + "), blue below, red above")
if any("quantiles" in c for c in columns):
    parts.append("classed columns: quantile classes with cut points pooled over the rows (same colour = same range "
                 "in every row); 'Brazil' = population-weighted mean" + (" (area-weighted for area-based columns)"
                 if any("quantiles" in c and c.get("weight") == "area" for c in columns) else ""))
header = " · ".join(parts)
fig.text(0.02, 1 - 0.51 / H, textwrap.fill(header, int(46 * len(columns))), fontsize=9.5, color=ps.TEXT2, va="top")
fig.savefig(sm.output[0], dpi=ps.DPI)
plt.close(fig)
# </figure>
