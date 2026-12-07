"""Spearman correlation matrices of the variables drawn on the municipal maps, one per period (Snakemake script).

Periods = config `maps.correlation.periods` (user decision 2026-12-07: the initial and the final period of the outcome
analyses, not one matrix per census year); the column `year` holds the period label.

Variables: every column of config `maps.grids` (a variable, or the share columns of a `predominant` column) plus
config `maps.correlation.extra` (mean altitude of the altitude map), grouped by map set in config order. Values come
from results/maps_correlation_matrix.tsv (Spearman rho, pairwise complete municipalities, Dutilleul spatially
corrected q adjusted over the mapped pairs of the year; scripts/exposome/maps_correlation_matrix.py), nothing is
recomputed. A variable without values in a
census year (e.g. vaccination 2022, fire hotspots 2000) is left out of that year's matrix.
Outputs: results/maps_correlation.tsv (year, both variables with their number in that year's figure, group and
label, rho, effect_size, n, n_eff, q_spatial, marked) and
plots/maps_correlation_<year>.png: lower triangle, rho written in every cell, bold when the spatially corrected
q < config `exposome.alpha`, with an asterisk when it is also of a Cohen effect size listed in config
`maps.correlation.mark_effect` (small |rho| 0.1-0.3, moderate 0.3-0.5, large >= 0.5; column `effect_size`);
diverging heatmap palette of plot_style on a fixed -1 to 1 scale (blue negative, white
0, red positive), so the periods compare directly; rows "n. label", columns numbered; brackets name the map sets.
"""
import os
import sys
import textwrap

import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "mortality"))
import plot_style as ps  # noqa: E402

sys.path.insert(0, sm.scriptdir)
from map_variables import map_variables  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()
alpha = float(sm.config["exposome"]["alpha"])
mark_effect = set(sm.config["maps"]["correlation"]["mark_effect"])
COHEN = {"small": 0.1, "moderate": 0.3, "large": 0.5}   # lower |rho| bound of each class (column effect_size)
if not mark_effect <= set(COHEN):
    raise ValueError(f"maps.correlation.mark_effect must be among {sorted(COHEN)}")
mark_min = min(COHEN[c] for c in mark_effect)
mark_text = f"* = bold and |rho| >= {mark_min:g} ({', '.join(c for c in COHEN if c in mark_effect)} effect, Cohen)"
order, group_of, short = map_variables(sm.config)

cor = pd.read_csv(sm.input.table, sep="\t", dtype={"year": str})
PERIODS = {str(k): [int(y) for y in v] for k, v in sm.config["maps"]["correlation"]["periods"].items()}


def period_text(label):
    """'2000-2010' -> '2000–2010 (mean of the 2000 and 2010 censuses)'; a single census -> '2022 census'."""
    ys = PERIODS[label]
    if len(ys) == 1:
        return f"{ys[0]} census"
    return f"{label.replace('-', '–')} (mean of the {' and '.join(map(str, ys))} censuses)"

dic = pd.read_csv(sm.input.dictionary, sep="\t").set_index("variable")
unknown = [v for v in order if v not in dic.index]
if unknown:
    raise ValueError(f"not in the exposome dictionary: {unknown}")
sub = cor[cor["var1"].isin(order) & cor["var2"].isin(order)].copy()
rows = []
for r in sub.itertuples():
    rows.append({"year": r.year, "var1": r.var1, "var2": r.var2, "group1": group_of[r.var1],
                 "group2": group_of[r.var2], "label1": short[r.var1], "label2": short[r.var2], "rho": r.rho,
                 "effect_size": r.effect_size, "n": r.n, "n_eff": r.n_eff, "q_spatial": r.q_spatial,
                 "marked": bool(r.q_spatial < alpha and r.effect_size in mark_effect)})
table = pd.DataFrame(rows)
table["key"] = table["var1"].map(order.index) * 1000 + table["var2"].map(order.index)
table = table.sort_values(["year", "key"]).drop(columns="key")
present_by_year = {y: [v for v in order if v in set(g["var1"]) | set(g["var2"])] for y, g in table.groupby("year")}
for k in ("1", "2"):   # number of the variable in that year's figure (row "n. label", column n)
    table["number" + k] = [present_by_year[y].index(v) + 1 for y, v in zip(table["year"], table["var" + k])]
first = ["year", "var1", "var2", "number1", "number2"]
table = table[first + [c for c in table.columns if c not in first]]
table.to_csv(sm.output.table, sep="\t", index=False)

# <figure name="maps_correlation">
cmap = LinearSegmentedColormap.from_list("div", ps.HEATMAP)
norm = TwoSlopeNorm(vcenter=0, vmin=-1, vmax=1)
for year, out in zip([str(y) for y in sm.params.years], sm.output.plots):
    t = table[table["year"] == year]
    present = [v for v in order if v in set(t["var1"]) | set(t["var2"])]
    k = len(present)
    idx = {v: i for i, v in enumerate(present)}
    rho = np.full((k, k), np.nan)
    sig = np.zeros((k, k), dtype=bool)
    mark = np.zeros((k, k), dtype=bool)
    for r in t.itertuples():
        i, j = sorted((idx[r.var1], idx[r.var2]), reverse=True)   # lower triangle: row > column
        rho[i, j] = r.rho
        sig[i, j] = r.q_spatial < alpha
        mark[i, j] = r.marked
    cell = 0.34
    left, top, bottom, right = 3.6, 1.35, 0.95, 0.3
    fig = plt.figure(figsize=(left + k * cell + right, top + k * cell + bottom))
    W, H = fig.get_size_inches()
    ax = fig.add_axes([left / W, bottom / H, k * cell / W, k * cell / H])
    shown = np.where(np.tril(np.ones((k, k), dtype=bool), -1), rho, np.nan)
    rgba = cmap(norm(np.nan_to_num(shown)))
    rgba[np.isnan(shown)] = (1, 1, 1, 0)
    rgba[np.tril(np.ones((k, k), dtype=bool), -1) & np.isnan(rho)] = plt.matplotlib.colors.to_rgba(ps.HEATMAP_NA)
    ax.imshow(rgba, interpolation="nearest", aspect="equal")
    for i in range(k):
        for j in range(i):
            if np.isnan(rho[i, j]):
                continue
            txt = f"{rho[i, j]:.2f}".replace("0.", ".").replace("-.00", ".00") + ("*" if mark[i, j] else "")
            ax.text(j, i, txt, ha="center", va="center", fontsize=5.6,
                    fontweight="bold" if sig[i, j] else "normal",
                    color="white" if abs(rho[i, j]) > 0.6 else ps.TEXT)
    ax.set_xticks(range(k), [str(i + 1) for i in range(k)], fontsize=7)
    ax.set_yticks(range(k), [f"{i + 1}. {short[v]}" for i, v in enumerate(present)], fontsize=8)
    ax.tick_params(length=0, top=True, labeltop=True)   # column numbers above and below the matrix
    ax.grid(False)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_xlim(-0.5, k - 0.5)
    ax.set_ylim(k - 0.5, -0.5)
    # brackets with the map-set names, left of the row labels; light lines between groups
    trans = ax.get_yaxis_transform()
    start = 0
    for gl in dict.fromkeys(group_of[v] for v in present):
        n_g = sum(group_of[v] == gl for v in present)
        end = start + n_g - 1
        x = -2.55 / (k * cell)
        ax.plot([x, x], [start - 0.4, end + 0.4], transform=trans, color=ps.TEXT2, lw=0.8, clip_on=False)
        for yy in (start - 0.4, end + 0.4):
            ax.plot([x, x + 0.06 / (k * cell)], [yy, yy], transform=trans, color=ps.TEXT2, lw=0.8, clip_on=False)
        fit = max(6, int(n_g * cell / 0.075))   # ~0.075 in per bold 8.5 pt character: wrap to the bracket height
        ax.text(x - 0.08 / (k * cell), (start + end) / 2, textwrap.fill(gl, fit, break_long_words=False), transform=trans, rotation=90,
                ha="right", va="center", ma="center", fontsize=8.5, color=ps.TEXT, fontweight="bold")
        if start > 0:
            ax.plot([-0.5, start - 0.5], [start - 0.5, start - 0.5], color="white", lw=1.6)
            ax.plot([start - 0.5, start - 0.5], [start - 0.5, k - 0.5], color="white", lw=1.6)
        start = end + 1
    cax = fig.add_axes([(left + k * cell * 0.55) / W, (bottom + k * cell * 0.86) / H, k * cell * 0.4 / W, 0.12 / H])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal")
    cb.set_ticks([-1, -0.5, 0, 0.5, 1])
    cb.ax.tick_params(labelsize=8, colors=ps.TEXT2, length=0)
    cb.outline.set_visible(False)
    cb.set_label("Spearman rho", fontsize=8.5, color=ps.TEXT2)
    n_med = int(t["n"].median())
    fig.text(0.02, 1 - 0.3 / H, f"Correlation between the mapped variables, {period_text(year)}", fontsize=14,
             fontweight="bold", color=ps.TEXT, va="top")
    fig.text(0.02, 1 - 0.72 / H,
             f"Spearman rho over municipalities (pairwise complete, median n {n_med:,}); {k} variables with values "
             f"in the period\nbold = spatially corrected q < {alpha:g} (Dutilleul effective sample size, "
             f"Benjamini-Hochberg); {mark_text}",
             fontsize=8.5, color=ps.TEXT2, va="top", linespacing=1.5)
    fig.savefig(out, dpi=ps.DPI)
    plt.close(fig)
    tri = t.assign(a=t["rho"].abs())
    print(f"{year}: {k} variables, {len(t)} pairs, |rho| > 0.7: {(tri['a'] > 0.7).sum()}, spatial q < {alpha}: "
          f"{(t['q_spatial'] < alpha).sum()}, marked (*): {int(t['marked'].sum())}", file=sys.stderr)
# </figure>
