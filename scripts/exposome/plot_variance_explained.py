"""Variance explained figures (Snakemake script).

Reads results/variance_explained.tsv (variance_explained.py). Two figures, both with the cross-validated R2 of the
`random` scheme (share of the between-municipality variance of mortality beyond Poisson noise):

- variance_explained.png: left, dot plot per cancer site of the baseline and exposome sets, the best single
  exposure and the exposome under leave-one-state-out cross-validation; right, heatmap site x exposure domain.
- variance_explained_single.png: heatmap site x exposure, top = exposure alone, bottom = gain over state +
  death-certificate indicators. Colours: plot_style.HEATMAP, TwoSlopeNorm centred on 0 (R2 < 0 = worse than the
  national mean out of sample).
"""
import os
import sys

import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "mortality"))
import plot_style as ps  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()
res = pd.read_csv(sm.input.table, sep="\t", keep_default_na=False, na_values=[""])
res["added_to"] = res["added_to"].fillna("")
var = pd.read_csv(sm.input.variables, sep="\t")
years = sm.config["exwas"]["years"]
folds = sm.config["variance_explained"]["folds"]
sites = list(sm.config["asr"]["sites"])
cmap = LinearSegmentedColormap.from_list("div", ps.HEATMAP)
num = {v: i + 1 for i, v in enumerate(var["variable"])}          # same numbers as the correlation figure
lab = dict(zip(var["variable"], var["label"]))
dom = dict(zip(var["variable"], var["domain"]))
cv = res[res["scheme"] == "random"]


def pct(v):
    """Percent label; small negative values keep their sign and one decimal (the blue arm of the colour scale
    is stretched to the data minimum, so a near-zero negative R2 is dark blue)."""
    if v <= -0.0005:
        return f"−{abs(100 * v):.1f}" if v > -0.01 else f"−{abs(100 * v):.0f}"
    return f"{max(100 * v, 0):.0f}"


def style_heatmap(ax):
    ax.tick_params(length=0)
    ax.grid(False)
    for s in ax.spines.values():
        s.set_visible(False)


def draw(ax, M, norm, fontsize=8):
    im = ax.imshow(M.to_numpy(), cmap=cmap, norm=norm, aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            v = M.iat[i, j]
            ax.text(j, i, pct(v), ha="center", va="center", fontsize=fontsize,
                    color="white" if abs(norm(v) - 0.5) > 0.33 else ps.TEXT)
    style_heatmap(ax)
    return im


# <figure name="variance_explained">
series = [("State", "State", "o", True), ("Certificate", "Death-certificate indicators", "o", True),
          ("State + certificate", "State + certificate", "o", True),
          ("best_single", "Best single exposure", "D", True), ("Exposome", "Exposome (27 exposures)", "s", True),
          ("Exposome + state + certificate", "Exposome + state + certificate", "s", True),
          ("Exposome LOSO", "Exposome, leave-one-state-out CV", "s", False)]
single = cv[(cv["kind"] == "single") & (cv["added_to"] == "")]
best = single.loc[single.groupby("site")["r2"].idxmax()].set_index("site")
loso = res[(res["scheme"] == "leave_one_state_out") & (res["set"] == "Exposome")].set_index("site")["r2"]
value = {s: cv[cv["set"] == s].set_index("site")["r2"] for s, *_ in series if s in set(cv["set"])}
value["best_single"] = best["r2"]
value["Exposome LOSO"] = loso
domains = list(dict.fromkeys(var.loc[var["variable"].isin(single["set"]), "domain"]))
D = cv[cv["kind"] == "domain"].pivot(index="site", columns="set", values="r2").reindex(index=sites, columns=domains)

fig, (ax, axh) = plt.subplots(1, 2, figsize=(15, 7.2), gridspec_kw=dict(width_ratios=[1.35, 1], wspace=0.05))
y = np.arange(len(sites))
for k, (s, name, marker, filled) in enumerate(series):
    c = ps.PALETTE[k]
    v = value[s].reindex(sites).to_numpy()
    ax.scatter(100 * v, y, s=46, marker=marker, color=c if filled else "white", edgecolor=c, linewidth=1.4,
               zorder=3, label=name)
for i, site in enumerate(sites):
    ax.text(100 * best.loc[site, "r2"], i - 0.32, f"{num[best.loc[site, 'set']]}", ha="center", va="center",
            fontsize=6.5, color=ps.PALETTE[3])
ax.axvline(0, color=ps.TEXT2, linewidth=0.8)
ax.set_yticks(y, sites, fontsize=9)
ax.invert_yaxis()
ax.grid(axis="x")
ax.grid(axis="y", visible=False)
ax.set_xlabel(f"Variance explained, {folds}-fold cross-validated R² (%)")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.1), ncol=3, frameon=False, fontsize=8.5)
ax.set_title("Predictor sets", fontsize=11)

norm = TwoSlopeNorm(0, min(np.nanmin(D.to_numpy()), -1e-3), np.nanmax(D.to_numpy()))
draw(axh, D, norm, fontsize=8.5)
axh.set_yticks([])
axh.set_xticks(range(len(domains)), domains, rotation=40, ha="right", rotation_mode="anchor", fontsize=9)
axh.set_title("Exposure domains (all exposures of the domain together)", fontsize=11)
fig.suptitle(f"How much of the municipal variation in cancer mortality is explained, Brazil {years[0]}–{years[1]}",
             x=0.02, ha="left", fontsize=14, fontweight="bold", color=ps.TEXT)
fig.text(0.02, 0.935, "Share of the between-municipality variance of the relative risk beyond Poisson noise "
         "(1 − α / α of the null model, negative binomial, offset = expected deaths by age and sex); "
         f"{folds}-fold cross-validation\nnumbers under ◆ = exposure number as in the exposome correlation figure · "
         "values in %; < 0 = worse than the national mean out of sample", fontsize=9.5, color=ps.TEXT2, va="top")
fig.subplots_adjust(left=0.13, right=0.98, top=0.83, bottom=0.25)
fig.savefig(sm.output.overview, dpi=ps.DPI)
plt.close(fig)
# </figure>

# <figure name="variance_explained_single">
exposures = [v for v in var["variable"] if v in set(single["set"])]
alone = single.pivot(index="site", columns="set", values="r2").reindex(index=sites, columns=exposures)
gain = (cv[(cv["kind"] == "single") & (cv["added_to"] != "")]
        .pivot(index="site", columns="set", values="r2").reindex(index=sites, columns=exposures))
both = np.concatenate([alone.to_numpy(), gain.to_numpy()])
norm = TwoSlopeNorm(0, min(np.nanmin(both), -1e-3), np.nanmax(both))
fig, axes = plt.subplots(2, 1, figsize=(16, 14), sharex=True)
for ax, M, title in [(axes[0], alone, "Exposure alone"),
                     (axes[1], gain, "Gain over state + death-certificate indicators")]:
    im = draw(ax, M, norm, fontsize=7.5)
    ax.set_yticks(range(len(sites)), sites, fontsize=9)
    starts = [j for j in range(len(exposures)) if j == 0 or dom[exposures[j]] != dom[exposures[j - 1]]]
    for st in starts[1:]:
        ax.axvline(st - 0.5, color="white", linewidth=3)
    for k, st in enumerate(starts):
        end = starts[k + 1] if k + 1 < len(starts) else len(exposures)
        ax.text((st + end - 1) / 2, -0.75, dom[exposures[st]], ha="center", va="bottom", fontsize=8.5,
                fontweight="bold", color=ps.TEXT)
    ax.set_title(title, fontsize=11, pad=24)
axes[-1].set_xticks(range(len(exposures)), [f"{num[e]}. {lab[e]}" for e in exposures], rotation=60, ha="right",
                    rotation_mode="anchor", fontsize=8.5)
cb = fig.colorbar(im, cax=fig.add_axes([0.915, 0.45, 0.012, 0.35]))
cb.set_label("Cross-validated R² (%)", color=ps.TEXT2)
cb.formatter = plt.FuncFormatter(lambda v, _: f"{100 * v:.0f}")
cb.update_ticks()
cb.outline.set_visible(False)
fig.suptitle(f"Variance of municipal cancer mortality explained by each exposure, Brazil {years[0]}–{years[1]}",
             x=0.02, ha="left", fontsize=14, fontweight="bold", color=ps.TEXT)
fig.text(0.02, 0.955, "Share of the between-municipality variance beyond Poisson noise (negative binomial, offset = "
         f"expected deaths), {folds}-fold cross-validated, in %; bottom: R² of state + certificate + exposure minus R² "
         "of state + certificate", fontsize=9.5, color=ps.TEXT2, va="top")
fig.subplots_adjust(left=0.1, right=0.9, top=0.91, bottom=0.22, hspace=0.18)
fig.savefig(sm.output.single, dpi=ps.DPI)
plt.close(fig)
# </figure>
