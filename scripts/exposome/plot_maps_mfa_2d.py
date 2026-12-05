"""Scatter plots of the municipal scores on the first three MFA dimensions, in pairs, one figure per census year
(Snakemake script; tables from scripts/exposome/maps_mfa.py).

plots/maps_mfa_scores_2d_<year>.png: rows = analyses (config `maps.mfa.analyses`: total, between states, within
states), columns = dimension pairs Dim1 x Dim2, Dim1 x Dim3, Dim2 x Dim3; scores in weighted SD units (0 = weighted
mean, grey reference lines), coloured by region (plot_style.REGION_COLOURS), points in random order. In the
between-states analysis every municipality has its state's score, so each state is drawn once, as a larger point
labelled with its abbreviation. Each axis names its share of variance and the variables with the largest positive and
negative loadings (a dimension number does not describe the same variables in every row). Signs oriented as in
maps_mfa.py (like the total analysis of the reference year).
"""
import os
import sys
import textwrap
from itertools import combinations

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "mortality"))
import plot_style as ps  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

ps.apply()
cfg = sm.config["maps"]["mfa"]
alabels = cfg["analyses"]
wlabel = sm.config["maps"]["pca"]["weights"][cfg["weight"]]
years = [int(y) for y in sm.params.years]
K = int(cfg["components"])
pairs = list(combinations(range(1, min(K, 3) + 1), 2))
eigs = pd.read_csv(sm.input.eigenvalues, sep="\t")
loads = pd.read_csv(sm.input.loadings, sep="\t")
scores = pd.read_csv(sm.input.scores, sep="\t", dtype={"mun": str})
uf = pd.read_csv(sm.input.regions, sep="\t", dtype={"uf": str}).set_index("uf")
scores["uf"] = scores["mun"].str[:2]
scores["region"] = scores["uf"].map(uf["region"])
if scores["region"].isna().any():
    raise ValueError(f"municipalities without region: {scores.loc[scores['region'].isna(), 'mun'].unique()[:5]}")
rng = np.random.default_rng(1)


def axis_label(y, a, k):
    r = eigs[(eigs["year"] == y) & (eigs["analysis"] == a) & (eigs["component"] == k)].iloc[0]
    g = loads[(loads["year"] == y) & (loads["analysis"] == a) & (loads["component"] == k)
              & (loads["role"] == "active")].sort_values("loading")
    return f"Dim{k} ({r.variance_pct:.1f}%): + {g['label'].iloc[-1]} / − {g['label'].iloc[0]}"


# <figure name="maps_mfa_scores_2d">
for year, out in zip(years, sm.output):
    nr, nc = len(alabels), len(pairs)
    fig, axes = plt.subplots(nr, nc, figsize=(5.6 * nc + 0.9, 5.3 * nr + 1.5), squeeze=False)
    for i, a in enumerate(alabels):
        s = scores[(scores["year"] == year) & (scores["analysis"] == a)]
        between = a == "between"
        if between:
            s = s.drop_duplicates("uf")
            if not s.groupby("uf").size().eq(1).all():
                raise ValueError("between-state scores are not constant within states")
        else:
            s = s.iloc[rng.permutation(len(s))]
        colours = s["region"].map(ps.REGION_COLOURS)
        lim = {k: (s[f"dim{k}"].min() - 0.3, s[f"dim{k}"].max() + 0.3) for k in range(1, 4)}
        for j, (p, q) in enumerate(pairs):
            ax = axes[i, j]
            ax.axhline(0, color=ps.REFERENCE, lw=0.6, zorder=0)
            ax.axvline(0, color=ps.REFERENCE, lw=0.6, zorder=0)
            if between:
                ax.scatter(s[f"dim{p}"], s[f"dim{q}"], c=colours, s=70, alpha=0.9, linewidths=1.2,
                           edgecolors="white", zorder=2)
                for r in s.itertuples():
                    ax.annotate(uf.loc[r.uf, "abbreviation"], (getattr(r, f"dim{p}"), getattr(r, f"dim{q}")),
                                xytext=(5, 3), textcoords="offset points", fontsize=7.5, color=ps.TEXT, zorder=3)
            else:
                ax.scatter(s[f"dim{p}"], s[f"dim{q}"], c=colours, s=4, alpha=0.55, linewidths=0, rasterized=True)
            ax.set_xlim(lim[p])
            ax.set_ylim(lim[q])
            ax.set_xlabel(textwrap.fill(axis_label(year, a, p), 48), fontsize=8.5, color=ps.TEXT2)
            ax.set_ylabel(textwrap.fill(axis_label(year, a, q), 48), fontsize=8.5, color=ps.TEXT2)
            ax.tick_params(labelsize=8, colors=ps.TEXT2)
            ax.grid(False)
            if j == 0:
                share = eigs[(eigs["year"] == year) & (eigs["analysis"] == a)]["inertia_share_pct"].iloc[0]
                ax.text(-0.3, 0.5, f"{alabels[a]}\n({share:.0f}% of the inertia)", transform=ax.transAxes,
                        rotation=90, ha="right", va="center", fontsize=11.5, fontweight="bold", color=ps.TEXT,
                        linespacing=1.3)
            if i == 0:
                ax.set_title(f"Dim{p} × Dim{q}", fontsize=12, fontweight="bold", color=ps.TEXT, loc="left", pad=10)
        means = s.groupby("region")[["dim1", "dim2", "dim3"]].mean()
        print(f"{year} {a}: region means\n{means.round(2).to_string()}", file=sys.stderr)
    handles = [Line2D([], [], marker="o", ls="", color=c, markersize=7, label=r) for r, c in ps.REGION_COLOURS.items()]
    fig.legend(handles=handles, loc="lower center", ncol=len(handles), frameon=False, fontsize=10.5,
               labelcolor=ps.TEXT, bbox_to_anchor=(0.5, 0.0))
    W, H = fig.get_size_inches()
    fig.suptitle(f"Multiple factor analysis of the mapped variables: municipal scores, {year}", x=0.015,
                 y=1 - 0.2 / H, ha="left", fontsize=15, fontweight="bold", color=ps.TEXT)
    fig.text(0.015, 1 - 0.55 / H, textwrap.fill(
        f"One point per municipality (scores in weighted SD units, municipalities weighted by the {wlabel.lower()}; "
        "0 = weighted mean), coloured by region. Between states: every municipality has its state's score, so each "
        "state is one labelled point. Within states: deviation of each municipality from its state's mean. Each axis "
        "names its share of the analysis' variance and the variables with the largest positive (+) and negative (−) "
        f"loadings. Signs oriented like the total {sm.config['maps']['pca']['reference']['year']} analysis.",
        int(W * 15)), fontsize=9, color=ps.TEXT2, va="top", linespacing=1.4)
    fig.subplots_adjust(left=0.1, right=0.985, bottom=0.08, top=1 - 1.25 / H, wspace=0.32, hspace=0.42)
    fig.savefig(out, dpi=ps.DPI)
    plt.close(fig)
# </figure>
