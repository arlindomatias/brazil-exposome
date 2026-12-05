"""Figures of the weighted PCA of the mapped variables (Snakemake script; tables from scripts/exposome/maps_pca.py).

- plots/maps_pca_loadings_<year>.png: heatmap of the loadings (correlation of each variable with each component),
  rows = variables in map order with the map-set brackets of the correlation matrices (supplementary variables marked
  "suppl."), columns = components 1..K of each weighting (config `maps.pca.weights`); column headers give the share of
  variance and, for the weighted versions, the most similar unweighted component and its Tucker congruence; fixed
  -1..1 diverging scale (plot_style.HEATMAP).
- plots/maps_pca_scores_pc<k>.png (config `maps.pca.map_components`): municipal maps of the component scores (weighted
  SD units), rows = census years, columns = weightings; one diverging colour scale per figure, white = 0 (the weighted
  mean of the version), ends = the 1st and 99th percentiles over all panels (beyond them the end colour); each panel
  names its share of variance and the variables with the largest positive and negative loadings, because a component
  number does not mean the same thing in every panel. Outlines from scripts/geo/outline.py.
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
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "geo"))
sys.path.insert(0, sm.scriptdir)
import plot_style as ps  # noqa: E402
import mesh  # noqa: E402
import outline  # noqa: E402
from map_variables import map_variables  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()
cfg = sm.config["maps"]["pca"]
wlabels = cfg["weights"]
order, group_of, short = map_variables(sm.config)
var = pd.read_csv(sm.input.variance, sep="\t")
loads = pd.read_csv(sm.input.loadings, sep="\t")
scores = pd.read_csv(sm.input.scores, sep="\t", dtype={"mun": str})
K = int(cfg["components"])
years = [int(y) for y in sm.params.years]
cmap = LinearSegmentedColormap.from_list("div", ps.HEATMAP)

# <figure name="maps_pca_loadings">
norm = TwoSlopeNorm(vcenter=0, vmin=-1, vmax=1)
for year, out in zip(years, sm.output.loadings):
    ly = loads[loads["year"] == year]
    vy = var[var["year"] == year].set_index(["weighting", "component"])
    present = [v for v in order if v in set(ly["variable"])]
    role = ly.drop_duplicates("variable").set_index("variable")["role"]
    cols = [(w, k) for w in wlabels for k in range(1, K + 1)]
    L = ly.pivot_table(index="variable", columns=["weighting", "component"], values="loading").reindex(
        index=present, columns=pd.MultiIndex.from_tuples(cols))
    n, m = len(present), len(cols)
    cell = 0.36
    left, top, bottom, right = 3.7, 2.45, 0.5, 0.3
    cw = cell * 1.95                     # column width (in)
    fig = plt.figure(figsize=(left + m * cw + right, top + n * cell + bottom))
    W, H = fig.get_size_inches()
    ax = fig.add_axes([left / W, bottom / H, m * cw / W, n * cell / H])
    ax.imshow(cmap(norm(L.to_numpy())), interpolation="nearest", aspect="auto")
    for i in range(n):
        for j in range(m):
            x = L.iat[i, j]
            ax.text(j, i, f"{x:.2f}".replace("0.", ".").replace("-.00", ".00"), ha="center", va="center",
                    fontsize=6.5, color="white" if abs(x) > 0.6 else ps.TEXT,
                    fontstyle="italic" if role[present[i]] == "supplementary" else "normal")
    for j in range(K, m, K):
        ax.axvline(j - 0.5, color="white", lw=3)
    ax.set_xticks([])
    ax.set_yticks(range(n), [short[v] + (" (suppl.)" if role[v] == "supplementary" else "") for v in present],
                  fontsize=8)
    for t, v in zip(ax.get_yticklabels(), present):
        if role[v] == "supplementary":
            t.set_fontstyle("italic")
    ax.tick_params(length=0)
    ax.grid(False)
    for sp in ax.spines.values():
        sp.set_visible(False)
    # column headers: weighting over its components, then PC, variance and similarity to the unweighted version
    for j, (w, k) in enumerate(cols):
        r = vy.loc[(w, k)]
        lines = [f"PC{k}", f"{r.variance_pct:.1f}%"]
        if w != "none":
            lines.append(f"~PC{int(r.closest_unweighted_component)} {r.congruence_closest:.2f}".replace("0.", "."))
        ax.text(j, -0.7, "\n".join(lines), ha="center", va="bottom", fontsize=7, color=ps.TEXT, linespacing=1.3)
    for b, w in enumerate(wlabels):
        kish = vy.loc[(w, 1)].kish_n_eff
        ax.text(b * K + (K - 1) / 2, -2.9, f"{wlabels[w]}\n(Kish n_eff {kish:,.0f})", ha="center", va="bottom",
                fontsize=8.5, fontweight="bold", color=ps.TEXT, linespacing=1.3)
    # map-set brackets on the left
    trans = ax.get_yaxis_transform()
    start = 0
    for gl in dict.fromkeys(group_of[v] for v in present):
        n_g = sum(group_of[v] == gl for v in present)
        end = start + n_g - 1
        x = -2.75 / (m * cw)
        ax.plot([x, x], [start - 0.4, end + 0.4], transform=trans, color=ps.TEXT2, lw=0.8, clip_on=False)
        for yy in (start - 0.4, end + 0.4):
            ax.plot([x, x + 0.06 / (m * cw)], [yy, yy], transform=trans, color=ps.TEXT2, lw=0.8,
                    clip_on=False)
        ax.text(x - 0.08 / (m * cw), (start + end) / 2,
                textwrap.fill(gl, max(6, int(n_g * cell / 0.075)), break_long_words=False), transform=trans,
                rotation=90, ha="right", va="center", ma="center", fontsize=8.5, color=ps.TEXT, fontweight="bold")
        if start > 0:
            ax.axhline(start - 0.5, color="white", lw=1.6)
        start = end + 1
    notin = var.loc[var["year"] == year, "variables_not_in_year"].dropna()
    notin = notin.iloc[0].split(",") if len(notin) else []
    fig.text(0.02, 1 - 0.25 / H, f"Principal components of the mapped variables, {year}", fontsize=14,
             fontweight="bold", color=ps.TEXT, va="top")
    sub = (f"Loading = correlation between the variable (weighted rank) and the component; "
           f"{int(vy['n_active'].iloc[0])} active variables, {int(vy['n_municipalities'].iloc[0]):,} municipalities, "
           f"{vy['imputed_pct'].iloc[0]:.1f}% of the values imputed (iterative PCA). Signs are arbitrary: each "
           f"component is oriented like the most similar one of the unweighted {cfg['reference']['year']} PCA. "
           f"~PCk = most similar unweighted component of {year} and its Tucker congruence (>= .95 same component, "
           f".85-.94 similar). Supplementary (italic): correlation only, not used to build the components."
           + (f" Not available in {year}: " + ", ".join(short[v] for v in notin) + "." if notin else ""))
    fig.text(0.02, 1 - 0.62 / H, textwrap.fill(sub, int(W * 15)), fontsize=8, color=ps.TEXT2, va="top",
             linespacing=1.4)
    fig.savefig(out, dpi=ps.DPI)
    plt.close(fig)
    print(f"{year}: loadings figure {n} variables x {m} columns", file=sys.stderr)
# </figure>

# <figure name="maps_pca_scores">
codes, shapes, state_lines = mesh.load_mesh(sm.input.municipalities, sm.input.states)
border = None
for k, out in zip(cfg["map_components"], sm.output.scores):
    col = f"pc{k}"
    lo, hi = np.percentile(scores[col], [1, 99])
    snorm = TwoSlopeNorm(vcenter=0, vmin=lo, vmax=hi)
    pw, ph = 4.3, 4.4
    left, top, bottom = 0.55, 1.25, 1.0
    fig = plt.figure(figsize=(left + pw * len(wlabels) + 0.2, top + ph * len(years) + bottom))
    W, H = fig.get_size_inches()
    for i, y in enumerate(years):
        for j, w in enumerate(wlabels):
            ax = fig.add_axes([(left + j * pw) / W, (bottom + (len(years) - 1 - i) * ph) / H, pw / W, (ph - 0.1) / H])
            s = scores[(scores["year"] == y) & (scores["weighting"] == w)].set_index("mun")[col]
            polys, colours = [], []
            for code, rs in zip(codes, shapes):
                x = s.get(code, np.nan)
                polys += rs
                colours += [ps.HEATMAP_NA if pd.isna(x) else cmap(snorm(np.clip(x, lo, hi)))] * len(rs)
            border = outline.draw(ax, polys, colours, state_lines, border)
            ax.autoscale_view()
            ax.set_aspect(1 / np.cos(np.radians(15)))
            ax.axis("off")
            g = loads[(loads["year"] == y) & (loads["weighting"] == w) & (loads["component"] == k)
                      & (loads["role"] == "active")].sort_values("loading")
            r = var[(var["year"] == y) & (var["weighting"] == w) & (var["component"] == k)].iloc[0]
            pos = ", ".join(g.tail(2)["label"].iloc[::-1])
            neg = ", ".join(g.head(2)["label"])
            ax.text(0.0, 0.0, f"{r.variance_pct:.1f}% of variance\n"
                    + textwrap.fill(f"+ {pos}", 34) + "\n" + textwrap.fill(f"− {neg}", 34),
                    transform=ax.transAxes, fontsize=7.5, color=ps.TEXT2, va="bottom", linespacing=1.3)
            if i == 0:
                ax.set_title(wlabels[w], fontsize=11, fontweight="bold", color=ps.TEXT, loc="left", pad=6)
            if j == 0:
                ax.text(-0.03, 0.5, str(y), transform=ax.transAxes, rotation=90, ha="right", va="center",
                        fontsize=12, fontweight="bold", color=ps.TEXT)
            print(f"PC{k} {y} {w}: score range {s.min():.2f} to {s.max():.2f}; + {pos}; - {neg}", file=sys.stderr)
    cax = fig.add_axes([(left + pw * 0.75) / W, 0.45 / H, (pw * (len(wlabels) - 1.5)) / W, 0.16 / H])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=snorm, cmap=cmap), cax=cax, orientation="horizontal")
    cb.set_ticks([lo, 0, hi], labels=[f"{lo:.1f} (P1)", "0 = weighted mean", f"{hi:.1f} (P99)"])
    cb.ax.tick_params(labelsize=9, colors=ps.TEXT2, length=0)
    cb.outline.set_visible(False)
    cb.set_label(f"Score on component {k} (weighted SD units)", fontsize=9.5, color=ps.TEXT2)
    fig.text(0.02, 1 - 0.2 / H, f"Principal component {k} of the mapped variables: municipal scores", fontsize=15,
             fontweight="bold", color=ps.TEXT, va="top")
    fig.text(0.02, 1 - 0.6 / H, textwrap.fill(
        f"One PCA per census year and weighting; the component numbered {k} can describe different variables in "
        "different panels (they are named under each map: + largest positive, − largest negative loadings). Signs "
        f"oriented like the unweighted {cfg['reference']['year']} PCA. Colours beyond the 1st and 99th percentiles of "
        "all panels take the end colour.", int(W * 15)), fontsize=9, color=ps.TEXT2, va="top", linespacing=1.4)
    fig.savefig(out, dpi=ps.DPI)
    plt.close(fig)
# </figure>
