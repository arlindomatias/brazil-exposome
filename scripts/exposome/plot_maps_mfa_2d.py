"""Scatter plots of the municipal scores on MFA Dim 1 x Dim 2 (Snakemake script; tables from scripts/exposome/maps_mfa.py).

User request 2026-12-05: only the Dim 1 x Dim 2 plots, the three of each census year joined in one 3 x 3 image.
plots/maps_mfa_scores_2d.png: rows = census years, columns = analyses (config `maps.mfa.analyses`: total, between
states, within states); scores in weighted SD units (0 = weighted mean, grey reference lines), coloured by region
(plot_style.REGION_COLOURS), points in random order. In the between-states analysis every municipality has its state's
score, so each state is drawn once, as a larger point labelled with its abbreviation. Each axis names its share of
variance and the variables with the largest positive and negative loadings (a dimension number does not describe the
same variables in every panel). Signs oriented as in maps_mfa.py (like the total analysis of the reference year).
"""
import os
import sys
import textwrap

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
wlabel = sm.config["maps"]["mfa"]["weights"][cfg["weight"]]
years = [int(y) for y in sm.params.years]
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
nr, nc = len(years), len(alabels)
fig, axes = plt.subplots(nr, nc, figsize=(5.6 * nc + 1.2, 5.3 * nr + 1.5), squeeze=False)
for i, year in enumerate(years):
    for j, a in enumerate(alabels):
        ax = axes[i, j]
        s = scores[(scores["year"] == year) & (scores["analysis"] == a)]
        between = a == "between"
        if between:
            s = s.drop_duplicates("uf")
            if not s.groupby("uf").size().eq(1).all():
                raise ValueError("between-state scores are not constant within states")
        else:
            s = s.iloc[rng.permutation(len(s))]
        colours = s["region"].map(ps.REGION_COLOURS)
        ax.axhline(0, color=ps.REFERENCE, lw=0.6, zorder=0)
        ax.axvline(0, color=ps.REFERENCE, lw=0.6, zorder=0)
        if between:
            ax.scatter(s["dim1"], s["dim2"], c=colours, s=70, alpha=0.9, linewidths=1.2, edgecolors="white", zorder=2)
            for r in s.itertuples():
                ax.annotate(uf.loc[r.uf, "abbreviation"], (r.dim1, r.dim2), xytext=(5, 3), textcoords="offset points",
                            fontsize=7.5, color=ps.TEXT, zorder=3)
        else:
            ax.scatter(s["dim1"], s["dim2"], c=colours, s=4, alpha=0.55, linewidths=0, rasterized=True)
        ax.set_xlim(s["dim1"].min() - 0.3, s["dim1"].max() + 0.3)
        ax.set_ylim(s["dim2"].min() - 0.3, s["dim2"].max() + 0.3)
        ax.set_xlabel(textwrap.fill(axis_label(year, a, 1), 48), fontsize=8.5, color=ps.TEXT2)
        ax.set_ylabel(textwrap.fill(axis_label(year, a, 2), 48), fontsize=8.5, color=ps.TEXT2)
        ax.tick_params(labelsize=8, colors=ps.TEXT2)
        ax.grid(False)
        share = eigs[(eigs["year"] == year) & (eigs["analysis"] == a)]["inertia_share_pct"].iloc[0]
        ax.set_title(f"{alabels[a]} ({share:.0f}% of the inertia)", fontsize=10.5, color=ps.TEXT, loc="left", pad=8)
        if j == 0:
            ax.text(-0.32, 0.5, str(year), transform=ax.transAxes, rotation=90, ha="right", va="center", fontsize=14,
                    fontweight="bold", color=ps.TEXT)
        means = s.groupby("region")[["dim1", "dim2"]].mean()
        print(f"{year} {a}: region means\n{means.round(2).to_string()}", file=sys.stderr)
handles = [Line2D([], [], marker="o", ls="", color=c, markersize=7, label=r) for r, c in ps.REGION_COLOURS.items()]
fig.legend(handles=handles, loc="lower center", ncol=len(handles), frameon=False, fontsize=10.5, labelcolor=ps.TEXT,
           bbox_to_anchor=(0.5, 0.0))
W, H = fig.get_size_inches()
fig.suptitle("Multiple factor analysis of the mapped variables: municipal scores on Dim 1 and Dim 2", x=0.015,
             y=1 - 0.2 / H, ha="left", fontsize=15, fontweight="bold", color=ps.TEXT)
fig.text(0.015, 1 - 0.55 / H, textwrap.fill(
    f"One point per municipality (scores in weighted SD units, municipalities weighted by the {wlabel.lower()}; "
    "0 = weighted mean), coloured by region; one MFA per census year (rows). Between states: every municipality has its "
    "state's score, so each state is one labelled point. Within states: deviation of each municipality from its state's "
    "mean. Each axis names its share of the analysis' variance and the variables with the largest positive (+) and "
    f"negative (−) loadings. Signs oriented like the total {cfg['reference']['year']} analysis.",
    int(W * 15)), fontsize=9, color=ps.TEXT2, va="top", linespacing=1.4)
fig.subplots_adjust(left=0.1, right=0.985, bottom=0.07, top=1 - 1.25 / H, wspace=0.32, hspace=0.42)
fig.savefig(sm.output[0], dpi=ps.DPI)
plt.close(fig)
# </figure>
