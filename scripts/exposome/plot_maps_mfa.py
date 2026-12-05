"""Figures of the multiple factor analysis of the mapped variables (Snakemake script; tables from
scripts/exposome/maps_mfa.py).

- plots/maps_mfa_loadings_<year>.png: loadings (correlation of each variable with each component) of the total,
  between-states and within-states analyses (config `maps.mfa.analyses`), components 1..K; rows = variables with the
  MFA group brackets (supplementary variables in italics); headers give each analysis' share of the total inertia,
  each component's share of the analysis' variance and, for between/within, the most similar total component and its
  Tucker congruence. Fixed -1..1 diverging scale (plot_style.HEATMAP).
- plots/maps_mfa_groups.png: one row per census year: (a) contribution (%) of each group to each component of the
  three analyses (sequential blues); (b) share of each group's inertia that lies between states (bars); (c) RV
  coefficients between groups, total analysis below the diagonal and within-states analysis above it.
- plots/maps_mfa_scores.png: municipal maps of component scores (weighted SD units), rows = census years, columns =
  config `maps.mfa.map_columns` (analysis, component); one diverging scale per column (ends = 1st and 99th
  percentiles over its rows, white = 0 = weighted mean); each panel names its share of variance and the variables with
  the largest positive and negative loadings. Outlines from scripts/geo/outline.py.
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
cfg = sm.config["maps"]["mfa"]
alabels = cfg["analyses"]
K = int(cfg["components"])
years = [int(y) for y in sm.params.years]
order, _, short = map_variables(sm.config)
eigs = pd.read_csv(sm.input.eigenvalues, sep="\t")
grp = pd.read_csv(sm.input.groups, sep="\t")
loads = pd.read_csv(sm.input.loadings, sep="\t")
rvt = pd.read_csv(sm.input.rv, sep="\t")
scores = pd.read_csv(sm.input.scores, sep="\t", dtype={"mun": str})
DIV = LinearSegmentedColormap.from_list("div", ps.HEATMAP)
BLUES = LinearSegmentedColormap.from_list("blues", ["#FFFFFF", "#08519C"])
wlabel = sm.config["maps"]["pca"]["weights"][cfg["weight"]]


def brackets(ax, present, group_of, width_in):
    """Group brackets left of the row labels, white separators between groups."""
    trans = ax.get_yaxis_transform()
    start = 0
    for gl in dict.fromkeys(group_of[v] for v in present):
        n_g = sum(group_of[v] == gl for v in present)
        end = start + n_g - 1
        x = -2.75 / width_in
        ax.plot([x, x], [start - 0.4, end + 0.4], transform=trans, color=ps.TEXT2, lw=0.8, clip_on=False)
        for yy in (start - 0.4, end + 0.4):
            ax.plot([x, x + 0.06 / width_in], [yy, yy], transform=trans, color=ps.TEXT2, lw=0.8, clip_on=False)
        ax.text(x - 0.08 / width_in, (start + end) / 2,
                textwrap.fill(gl, max(6, int(n_g * 0.36 / 0.075)), break_long_words=False), transform=trans,
                rotation=90, ha="right", va="center", ma="center", fontsize=8.5, color=ps.TEXT, fontweight="bold")
        if start > 0:
            ax.axhline(start - 0.5, color="white", lw=1.6)
        start = end + 1


# <figure name="maps_mfa_loadings">
norm = TwoSlopeNorm(vcenter=0, vmin=-1, vmax=1)
for year, out in zip(years, sm.output.loadings):
    ly = loads[loads["year"] == year]
    ey = eigs[eigs["year"] == year].set_index(["analysis", "component"])
    group_of = ly.drop_duplicates("variable").set_index("variable")["group"].to_dict()
    role = ly.drop_duplicates("variable").set_index("variable")["role"]
    gorder = list(dict.fromkeys(grp.loc[grp["year"] == year, "group"]))
    present = sorted(set(ly["variable"]), key=lambda v: (gorder.index(group_of[v]), order.index(v)))
    cols = [(a, k) for a in alabels for k in range(1, K + 1)]
    L = ly.pivot_table(index="variable", columns=["analysis", "component"], values="loading").reindex(
        index=present, columns=pd.MultiIndex.from_tuples(cols))
    n, m = len(present), len(cols)
    cell, cw = 0.36, 0.36 * 1.95
    left, top, bottom, right = 3.7, 2.45, 0.5, 0.3
    fig = plt.figure(figsize=(left + m * cw + right, top + n * cell + bottom))
    W, H = fig.get_size_inches()
    ax = fig.add_axes([left / W, bottom / H, m * cw / W, n * cell / H])
    ax.imshow(DIV(norm(L.to_numpy())), interpolation="nearest", aspect="auto")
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
    for j, (a, k) in enumerate(cols):
        r = ey.loc[(a, k)]
        lines = [f"Dim{k}", f"{r.variance_pct:.1f}%"]
        if a != "total":
            lines.append(f"~Dim{int(r.closest_total_component)} {r.congruence_closest:.2f}".replace("0.", "."))
        ax.text(j, -0.7, "\n".join(lines), ha="center", va="bottom", fontsize=7, color=ps.TEXT, linespacing=1.3)
    for b, a in enumerate(alabels):
        share = ey.loc[(a, 1)].inertia_share_pct
        ax.text(b * K + (K - 1) / 2, -2.9, f"{alabels[a]}\n({share:.0f}% of the inertia)", ha="center", va="bottom",
                fontsize=8.5, fontweight="bold", color=ps.TEXT, linespacing=1.3)
    brackets(ax, present, group_of, m * cw)
    fig.text(0.02, 1 - 0.25 / H, f"Multiple factor analysis of the mapped variables, {year}", fontsize=14,
             fontweight="bold", color=ps.TEXT, va="top")
    sub = (f"Groups = map sets (brackets), each weighted by 1 / its first eigenvalue so that none dominates; "
           f"municipalities weighted by the {wlabel.lower()}; variables as weighted ranks. Loading = correlation "
           f"between the variable and the component. Between states: each municipality replaced by its state's mean; "
           f"within states: deviation from it (total inertia = between + within). ~Dimk = most similar total "
           f"component and its Tucker congruence. Signs oriented like the total {sm.config['maps']['pca']['reference']['year']} "
           f"analysis. Supplementary (italic): correlation only.")
    fig.text(0.02, 1 - 0.62 / H, textwrap.fill(sub, int(W * 15)), fontsize=8, color=ps.TEXT2, va="top",
             linespacing=1.4)
    fig.savefig(out, dpi=ps.DPI)
    plt.close(fig)
    print(f"{year}: loadings figure {n} variables x {m} columns", file=sys.stderr)
# </figure>

# <figure name="maps_mfa_groups">
groups_all = list(dict.fromkeys(grp["group"]))
ny = len(years)
fig = plt.figure(figsize=(19, 4.6 * ny + 1.4))
W, H = fig.get_size_inches()
row_h = 4.6
for i, y in enumerate(years):
    gy = grp[grp["year"] == y]
    groups = [g for g in groups_all if g in set(gy["group"])]
    base = 0.55 + (ny - 1 - i) * row_h
    # (a) contributions
    cols = [(a, k) for a in alabels for k in range(1, K + 1)]
    C = gy.pivot_table(index="group", columns=["analysis", "component"], values="contribution_pct").reindex(
        index=groups, columns=pd.MultiIndex.from_tuples(cols))
    ax = fig.add_axes([2.3 / W, (base + 0.4) / H, 6.6 / W, (row_h - 1.6) / H])
    ax.imshow(BLUES(C.to_numpy() / 50), aspect="auto", interpolation="nearest")
    for r in range(len(groups)):
        for c in range(len(cols)):
            v = C.iat[r, c]
            ax.text(c, r, f"{v:.0f}", ha="center", va="center", fontsize=8,
                    color="white" if v > 30 else ps.TEXT)
    ax.set_yticks(range(len(groups)), [textwrap.fill(g, 24) for g in groups], fontsize=8.5)
    ax.set_xticks(range(len(cols)), [f"{alabels[a].split()[0]}\nDim{k}" for a, k in cols], fontsize=7.5)
    ax.tick_params(length=0)
    ax.grid(False)
    for sp in ax.spines.values():
        sp.set_visible(False)
    for j in range(K, len(cols), K):
        ax.axvline(j - 0.5, color="white", lw=3)
    ax.text(-0.02, 1.08, "Contribution of each group to each component (%)", transform=ax.transAxes,
            fontsize=10, fontweight="bold", color=ps.TEXT, ha="left")
    fig.text(0.25 / W, (base + 0.4 + (row_h - 1.6) / 2) / H, str(y), rotation=90, ha="left", va="center",
             fontsize=14, fontweight="bold", color=ps.TEXT)
    # (b) between-state share
    bs = gy.drop_duplicates("group").set_index("group").reindex(groups)
    ax = fig.add_axes([9.9 / W, (base + 0.4) / H, 2.6 / W, (row_h - 1.6) / H])
    ypos = np.arange(len(groups))
    ax.barh(ypos, bs["between_share_pct"], color=ps.PALETTE[0], height=0.6)
    ax.barh(ypos, 100 - bs["between_share_pct"], left=bs["between_share_pct"], color=ps.GRID, height=0.6)
    for yy, v in zip(ypos, bs["between_share_pct"]):
        ax.text(v - 2, yy, f"{v:.0f}%", ha="right", va="center", fontsize=8.5, color="white", fontweight="bold")
    tot = eigs[(eigs["year"] == y) & (eigs["analysis"] == "between")]["inertia_share_pct"].iloc[0]
    ax.set_ylim(len(groups) - 0.5, -0.5)
    ax.set_xlim(0, 100)
    ax.set_yticks([])
    ax.set_xticks([0, 50, 100], ["0", "50", "100%"], fontsize=8)
    ax.tick_params(colors=ps.TEXT2, length=0)
    ax.grid(False)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    ax.text(0, 1.08, f"Inertia between states (all groups {tot:.0f}%)", transform=ax.transAxes, fontsize=10,
            fontweight="bold", color=ps.TEXT, ha="left")
    # (c) RV: total below, within above the diagonal
    R = np.full((len(groups), len(groups)), np.nan)
    ry = rvt[rvt["year"] == y]
    for a, tri in (("total", np.tril_indices(len(groups), -1)), ("within", np.triu_indices(len(groups), 1))):
        piv = ry[ry["analysis"] == a].pivot(index="group1", columns="group2", values="rv").reindex(
            index=groups, columns=groups)
        R[tri] = piv.to_numpy()[tri]
    ax = fig.add_axes([14.9 / W, (base + 0.4) / H, (row_h - 1.6) / W, (row_h - 1.6) / H])
    img = BLUES(np.nan_to_num(R))
    img[np.isnan(R)] = (1, 1, 1, 1)
    ax.imshow(img, interpolation="nearest")
    for r in range(len(groups)):
        for c in range(len(groups)):
            if not np.isnan(R[r, c]):
                ax.text(c, r, f"{R[r, c]:.2f}".replace("0.", "."), ha="center", va="center", fontsize=8,
                        color="white" if R[r, c] > 0.6 else ps.TEXT)
    short_g = [g.split(",")[0].split(" and ")[0] for g in groups]
    ax.set_xticks(range(len(groups)), short_g, fontsize=7.5, rotation=40, ha="right")
    ax.set_yticks(range(len(groups)), short_g, fontsize=7.5)
    ax.tick_params(length=0)
    ax.grid(False)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.text(0, 1.08, "RV between groups: total ↙ · within states ↗", transform=ax.transAxes, fontsize=10,
            fontweight="bold", color=ps.TEXT, ha="left")
fig.text(0.012, 1 - 0.2 / H, "Multiple factor analysis of the mapped variables: the groups", fontsize=15,
         fontweight="bold", color=ps.TEXT, va="top")
fig.text(0.012, 1 - 0.58 / H, textwrap.fill(
    "Left: share of each component's inertia brought by each group (columns sum to 100%; Total / Between states / "
    "Within states analyses). Middle: share of each group's variation that is a difference between state means (rest "
    "= variation among municipalities of the same state). Right: RV coefficient (0 = unrelated, 1 = same configuration "
    "of municipalities) between the groups, in the total analysis (below the diagonal) and within states (above).",
    230), fontsize=9, color=ps.TEXT2, va="top", linespacing=1.4)
fig.savefig(sm.output.groups, dpi=ps.DPI)
plt.close(fig)
# </figure>

# <figure name="maps_mfa_scores">
codes, shapes, state_lines = mesh.load_mesh(sm.input.municipalities, sm.input.states)
border = None
mcols = [(a, int(k)) for a, k in cfg["map_columns"]]
pw, ph = 4.3, 4.4
left, top, bottom = 0.55, 1.25, 1.1
fig = plt.figure(figsize=(left + pw * len(mcols) + 0.2, top + ph * len(years) + bottom))
W, H = fig.get_size_inches()
for j, (a, k) in enumerate(mcols):
    sa = scores[scores["analysis"] == a]
    lo, hi = np.percentile(sa[f"dim{k}"], [1, 99])
    snorm = TwoSlopeNorm(vcenter=0, vmin=lo, vmax=hi)
    for i, y in enumerate(years):
        ax = fig.add_axes([(left + j * pw) / W, (bottom + (len(years) - 1 - i) * ph) / H, pw / W, (ph - 0.1) / H])
        s = sa[sa["year"] == y].set_index("mun")[f"dim{k}"]
        polys, colours = [], []
        for code, rs in zip(codes, shapes):
            x = s.get(code, np.nan)
            polys += rs
            colours += [ps.HEATMAP_NA if pd.isna(x) else DIV(snorm(np.clip(x, lo, hi)))] * len(rs)
        border = outline.draw(ax, polys, colours, state_lines, border)
        ax.autoscale_view()
        ax.set_aspect(1 / np.cos(np.radians(15)))
        ax.axis("off")
        g = loads[(loads["year"] == y) & (loads["analysis"] == a) & (loads["component"] == k)
                  & (loads["role"] == "active")].sort_values("loading")
        r = eigs[(eigs["year"] == y) & (eigs["analysis"] == a) & (eigs["component"] == k)].iloc[0]
        pos, neg = ", ".join(g.tail(2)["label"].iloc[::-1]), ", ".join(g.head(2)["label"])
        ax.text(0.0, 0.0, f"{r.variance_pct:.1f}% of the analysis' variance\n" + textwrap.fill(f"+ {pos}", 34)
                + "\n" + textwrap.fill(f"− {neg}", 34), transform=ax.transAxes, fontsize=7.5, color=ps.TEXT2,
                va="bottom", linespacing=1.3)
        if i == 0:
            ax.set_title(f"{alabels[a]}, Dim{k}", fontsize=11, fontweight="bold", color=ps.TEXT, loc="left", pad=6)
        if j == 0:
            ax.text(-0.03, 0.5, str(y), transform=ax.transAxes, rotation=90, ha="right", va="center",
                    fontsize=12, fontweight="bold", color=ps.TEXT)
        print(f"{a} dim{k} {y}: + {pos}; - {neg}", file=sys.stderr)
    cax = fig.add_axes([(left + j * pw + 0.1 * pw) / W, 0.55 / H, 0.8 * pw / W, 0.15 / H])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=snorm, cmap=DIV), cax=cax, orientation="horizontal")
    cb.set_ticks([lo, 0, hi], labels=[f"{lo:.1f}", "0", f"{hi:.1f}"])
    cb.ax.tick_params(labelsize=8.5, colors=ps.TEXT2, length=0)
    cb.outline.set_visible(False)
fig.text(0.015, 1 - 0.2 / H, "Multiple factor analysis of the mapped variables: municipal scores", fontsize=15,
         fontweight="bold", color=ps.TEXT, va="top")
fig.text(0.015, 1 - 0.6 / H, textwrap.fill(
    f"Scores in weighted SD units (municipalities weighted by the {wlabel.lower()}; 0 = weighted mean; colour ends = "
    "1st and 99th percentiles of each column). Total: national differences; within states: deviation from the "
    "municipality's state mean, i.e. contrasts inside each state. Each map names the variables with the largest "
    "positive (+) and negative (−) loadings.", int(W * 15)), fontsize=9, color=ps.TEXT2, va="top", linespacing=1.4)
fig.savefig(sm.output.scores, dpi=ps.DPI)
plt.close(fig)
# </figure>
