"""Group summary of the multiple factor analysis of the mapped variables (Snakemake script; tables from
scripts/exposome/maps_mfa.py).

plots/maps_mfa_groups.png: one row per census year: (a) contribution (%) of each group to each component of the
three analyses (config `maps.mfa.analyses`; sequential blues); (b) share of each group's inertia that lies between
states (bars); (c) RV coefficients between groups, total analysis below the diagonal and within-states analysis above
it. The loading heatmaps and municipal score maps were removed 2026-12-05 (user: the MFA is only meant to show how
municipalities and states separate or approach over the census years; see plots/maps_mfa_scores_2d.png).
"""
import os
import sys
import textwrap

import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "mortality"))
sys.path.insert(0, sm.scriptdir)
import plot_style as ps  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()
cfg = sm.config["maps"]["mfa"]
alabels = cfg["analyses"]
K = int(cfg["components"])
years = [int(y) for y in sm.params.years]
eigs = pd.read_csv(sm.input.eigenvalues, sep="\t")
grp = pd.read_csv(sm.input.groups, sep="\t")
rvt = pd.read_csv(sm.input.rv, sep="\t")
BLUES = LinearSegmentedColormap.from_list("blues", ["#FFFFFF", "#08519C"])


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
