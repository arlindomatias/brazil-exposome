"""Figures of the age analyses (Snakemake script): age at death, pyramid of cancer deaths, age-specific
rates, age-specific trends (heatmap), and the age-period-cohort results (cohort rate ratios, local drifts).
"""
import sys

import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FixedLocator, FuncFormatter, MaxNLocator, NullLocator

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.scriptdir)
import plot_style as ps  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()
cfg = sm.config
SEXW = {"all": "both sexes", "male": "men", "female": "women"}

# <figure name="age_at_death">
# Mean age at death per year: all cancers (black) and the sites of the per-site figure, same colours
aad = pd.read_csv(sm.input.age_at_death, sep="\t")
by_site = pd.read_csv(sm.input.by_site, sep="\t")
top = by_site.groupby("code")["deaths"].sum().sort_values(ascending=False).head(cfg["plots"]["top_sites"]).index
label_of = {v[0]: k for k, v in cfg["asr"]["sites"].items() if v != "ALL" and len(v) == 1}
sex_only = cfg["asr"].get("sex_only", {})
fig, ax = plt.subplots(figsize=(10, 5.4))
lines = {}
a = aad[(aad["site"] == "All cancers") & (aad["sex"] == "all")]
(lines["All cancers"],) = ax.plot(a["year"], a["mean_age"], color=ps.TEXT, linewidth=2.8, label="All cancers")
for colour, code in zip(ps.PALETTE, top):
    lab = label_of[code]
    a = aad[(aad["site"] == lab) & (aad["sex"] == sex_only.get(lab, "all"))]
    (lines[lab],) = ax.plot(a["year"], a["mean_age"], color=colour, linewidth=1.8,
                            label=lab + (f" ({SEXW[sex_only[lab]]})" if lab in sex_only else ""))
last = aad["year"].max()
end = {k: float(l.get_ydata()[-1]) for k, l in lines.items()}
order = sorted(end, key=end.get, reverse=True)
ax.legend([lines[k] for k in order], [f"{lines[k].get_label()}  {end[k]:.1f}" for k in order], frameon=False,
          loc="upper left", bbox_to_anchor=(1.01, 1), labelcolor=ps.TEXT, title=f"Ordered by {last} mean",
          title_fontproperties={"size": 9}, handlelength=1.8)
ax.set_xlim(aad["year"].min() - 0.5, last + 0.5)
ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=10))
ax.set_xlabel("Year of death")
ax.set_ylabel("Mean age at death (years)")
ax.yaxis.set_major_locator(MaxNLocator(integer=True))
ax.tick_params(length=0)
ps.title(ax, f"Mean age at death from cancer, Brazil, {aad['year'].min()}–{last}",
         "Both sexes unless stated · y axis does not start at zero")
fig.tight_layout()
fig.savefig(sm.output.age_at_death, dpi=ps.DPI)
plt.close(fig)
# </figure>

# <figure name="death_pyramid">
# Cancer deaths by 5-year age group and sex: bars = last year, black outline = first year
tab = pd.read_csv(sm.input.table, sep="\t")
y0, y1 = cfg["age"]["pyramid_years"]
pyr = tab[tab["year"].isin([y0, y1])].groupby(["year", "sex", "age_start"])["deaths"].sum().unstack([0, 1]).fillna(0)
pyr = pyr.reindex(range(0, 95, 5), fill_value=0)
ylab = [f"{a}–{a + 4}" for a in pyr.index[:-1]] + [f"{pyr.index[-1]}+"]
yy = np.arange(len(pyr))
fig, ax = plt.subplots(figsize=(10, 6.2))
for sex, sign, colour in [("male", -1, ps.PALETTE[0]), ("female", 1, ps.PALETTE[1])]:
    ax.barh(yy, sign * pyr[(y1, sex)], height=0.86, color=colour, edgecolor="white", linewidth=0.6)
    ax.barh(yy, sign * pyr[(y0, sex)], height=0.86, facecolor="none", edgecolor=ps.TEXT, linewidth=1.1)
ax.axvline(0, color=ps.TEXT2, linewidth=0.8)
ax.set_yticks(yy, ylab, fontsize=9)
lim = pyr.max().max() * 1.08
ax.set_xlim(-lim, lim)
ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{abs(v):,.0f}"))
ax.grid(axis="y", visible=False)
ax.grid(axis="x", color=ps.GRID)
ax.set_xlabel("Cancer deaths")
ax.set_ylabel("Age at death")
ax.tick_params(length=0)
ax.text(0.03, 0.97, "Men", transform=ax.transAxes, ha="left", va="top", fontsize=12, fontweight="bold", color=ps.TEXT)
ax.text(0.97, 0.97, "Women", transform=ax.transAxes, ha="right", va="top", fontsize=12, fontweight="bold", color=ps.TEXT)
ax.legend(handles=[Patch(facecolor=ps.PALETTE[0], label=f"Men, {y1}"), Patch(facecolor=ps.PALETTE[1], label=f"Women, {y1}"),
                   Patch(facecolor="none", edgecolor=ps.TEXT, label=f"Same sex, {y0}")],
          frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1), labelcolor=ps.TEXT)
ps.title(ax, f"Cancer deaths by age and sex, Brazil, {y0} and {y1}",
         f"Bars: {y1} · outline: {y0} · counts (not rates)")
fig.tight_layout()
fig.savefig(sm.output.pyramid, dpi=ps.DPI)
plt.close(fig)
# </figure>

# <figure name="age_specific_rates">
# All cancers, both sexes: death rate per age group and year; log scale (rates differ ~100-fold by age);
# ordinal blue ramp, darker = older
rates = pd.read_csv(sm.input.rates, sep="\t")
r = rates[(rates["site"] == "All cancers") & (rates["sex"] == "all")]
groups = list(dict.fromkeys(r["age_group"]))
RAMP = ["#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0f4a96", "#0e3d7e"]
ramp = RAMP[-len(groups):]
fig, ax = plt.subplots(figsize=(10, 5.6))
lines = {}
for g, colour in zip(groups, ramp):
    s = r[r["age_group"] == g]
    (lines[g],) = ax.plot(s["year"], s["rate"], color=colour, linewidth=2, label=g)
ax.set_yscale("log")
ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}" if v >= 1 else f"{v:g}"))
rl = r["year"].max()
ax.legend([lines[g] for g in groups[::-1]],
          [f"{g}  {r[(r['age_group'] == g) & (r['year'] == rl)]['rate'].iloc[0]:,.1f}" for g in groups[::-1]],
          frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1), labelcolor=ps.TEXT, title=f"Age ({rl} rate)",
          title_fontproperties={"size": 9}, handlelength=1.8)
ax.set_xlim(r["year"].min() - 0.5, rl + 0.5)
ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=10))
ax.set_xlabel("Year of death")
ax.set_ylabel("Cancer deaths per 100,000 (log scale)")
ax.tick_params(length=0, which="both")
ps.title(ax, f"Age-specific cancer death rates, Brazil, {r['year'].min()}–{rl}", "All cancers, both sexes")
fig.tight_layout()
fig.savefig(sm.output.rates, dpi=ps.DPI)
plt.close(fig)
# </figure>

# <figure name="age_specific_trends_both_sexes">
# Heatmaps of the annual percent change (quasi-Poisson) per site x age group, one figure per sex. Diverging:
# blue at the minimum, white at 0, red at the maximum, each arm scaled to its own extreme; the same scale
# (minimum and maximum over the three figures) in all three, so a colour means the same value everywhere.
tr = pd.read_csv(sm.input.trends, sep="\t")
cols = list(dict.fromkeys(tr["age_group"]))
cmap = LinearSegmentedColormap.from_list("div", ps.HEATMAP)
vmin, vmax = float(np.nanmin(tr["apc"])), float(np.nanmax(tr["apc"]))
norm = TwoSlopeNorm(0, min(vmin, -1e-9), max(vmax, 1e-9))
period = f"{int(rates['year'].min())}–{int(rates['year'].max())}"


def apc_heatmap(sex, output):
    t = tr[tr["sex"] == sex]
    rows = list(dict.fromkeys(t["site"]))
    M, LO, HI = (t.pivot(index="site", columns="age_group", values=v).loc[rows, cols]
                 for v in ("apc", "apc_lo", "apc_hi"))
    fig, ax = plt.subplots(figsize=(10, 0.42 * len(rows) + 1.9))
    ax.imshow(np.ma.masked_invalid(M.to_numpy()), cmap=cmap, norm=norm, aspect="auto")
    ax.imshow(np.where(M.isna(), 1.0, np.nan), cmap=LinearSegmentedColormap.from_list("na", [ps.HEATMAP_NA] * 2),
              aspect="auto")
    for i in range(len(rows)):
        for j in range(len(cols)):
            v = M.iat[i, j]
            if np.isnan(v):
                ax.text(j, i, "·", ha="center", va="center", fontsize=8, color=ps.TEXT2)
                continue
            sig = LO.iat[i, j] > 0 or HI.iat[i, j] < 0
            ax.text(j, i, f"{v:+.1f}", ha="center", va="center", fontsize=8,
                    color="white" if abs(norm(v) - 0.5) > 0.3 else ps.TEXT, fontweight="bold" if sig else "normal")
    ax.set_xticks(range(len(cols)), cols, fontsize=9)
    ax.set_yticks(range(len(rows)), rows, fontsize=9)
    ax.xaxis.set_ticks_position("bottom")
    ax.set_xlabel("Age group")
    ax.tick_params(length=0)
    ax.grid(False)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_xticks(np.arange(-0.5, len(cols)), minor=True)
    ax.set_yticks(np.arange(-0.5, len(rows)), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.5)
    ax.tick_params(which="minor", length=0)
    ps.title(ax, f"Annual percent change of age-specific cancer death rates, {SEXW[sex]}, Brazil, {period}",
             f"Quasi-Poisson on year · bold: 95% CI excludes 0 · grey: < {cfg['age']['min_deaths']} deaths · "
             f"scale {vmin:+.1f}% (min) to {vmax:+.1f}% (max), same in the three sex panels")
    fig.tight_layout()
    fig.savefig(output, dpi=ps.DPI)
    plt.close(fig)


apc_heatmap("all", sm.output.trends_all)
# </figure>

# <figure name="age_specific_trends_men">
apc_heatmap("male", sm.output.trends_male)
# </figure>

# <figure name="age_specific_trends_women">
apc_heatmap("female", sm.output.trends_female)
# </figure>

# <figure name="apc_cohort_rr">
# Cohort rate ratios (curvature + net drift, NCI convention) per series; log scale; band = 95% CI
coh = pd.read_csv(sm.input.cohort, sep="\t")
summ = pd.read_csv(sm.input.summary, sep="\t").set_index("series")
series = list(dict.fromkeys(coh["series"]))
ncol = 4
nrow = int(np.ceil(len(series) / ncol))


def panel_grid():
    """nrow x ncol panels sharing x; the unused slots of the last row are hidden, and the panel above each
    of them gets the x tick labels and label instead."""
    fig, axes = plt.subplots(nrow, ncol, figsize=(16, 3.2 * nrow), sharex=True)
    for ax in axes.flat[len(series):]:
        ax.axis("off")
    bottom = [axes[max(r for r in range(nrow) if r * ncol + c < len(series)), c] for c in range(ncol)]
    for ax in bottom:
        ax.tick_params(labelbottom=True)
    return fig, axes, bottom


fig, axes, bottom = panel_grid()
for ax, s in zip(axes.flat, series):
    c = coh[coh["series"] == s]
    ax.axhline(1, color=ps.REFERENCE, linewidth=0.9)
    ax.fill_between(c["cohort"], c["lo"], c["hi"], color=ps.PALETTE[0], alpha=0.18, linewidth=0)
    ax.plot(c["cohort"], c["rr"], color=ps.PALETTE[0], linewidth=2, marker="o", markersize=3.5)
    ref = c[c["reference"]]
    ax.scatter(ref["cohort"], ref["rr"], s=36, color=ps.TEXT, zorder=4)
    ax.set_yscale("log")
    span = c["hi"].max() / c["lo"].min()
    ax.yaxis.set_major_locator(FixedLocator(
        [0.8, 0.85, 0.9, 0.95, 1, 1.05, 1.1, 1.15, 1.2, 1.25] if span < 1.6
        else [0.1, 0.2, 0.3, 0.5, 0.7, 1, 1.5, 2, 3, 5, 7, 10]))
    ax.yaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.set_title(s, fontsize=10, loc="left", color=ps.TEXT, fontweight="bold")
    ax.text(0.02, 0.04, f"net drift {summ.loc[s, 'net_drift']:+.2f}%/yr", transform=ax.transAxes, fontsize=8.5,
            color=ps.TEXT2)
    ax.tick_params(length=0, labelsize=8, which="both")
for ax in bottom:
    ax.set_xlabel("Birth cohort (central year)")
for ax in axes[:, 0]:
    ax.set_ylabel("Rate ratio (log scale)")
fig.suptitle("Birth cohort rate ratios from age-period-cohort models, Brazil", x=0.01, ha="left", fontsize=14,
             fontweight="bold", color=ps.TEXT)
fig.text(0.01, 0.958, f"Ages {summ['ages'].iloc[0]}, periods {summ['periods'].iloc[0]} · relative to the "
         f"middle cohort (black point) · band: 95% CI", fontsize=9.5, color=ps.TEXT2)
fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig(sm.output.cohort, dpi=ps.DPI)
plt.close(fig)
# </figure>

# <figure name="apc_local_drifts">
# Local drifts (annual % change within each age group) with 95% CI; dashed = net drift
loc = pd.read_csv(sm.input.local, sep="\t")
fig, axes, bottom = panel_grid()
for ax, s in zip(axes.flat, series):
    d = loc[loc["series"] == s].reset_index(drop=True)
    x = np.arange(len(d))
    ax.axhline(0, color=ps.REFERENCE, linewidth=0.9)
    ax.axhline(summ.loc[s, "net_drift"], color=ps.TEXT2, linewidth=1, linestyle=(0, (4, 2)))
    ax.vlines(x, d["lo"], d["hi"], color=ps.PALETTE[0], linewidth=1.6)
    ax.scatter(x, d["local_drift"], s=22, color=ps.PALETTE[0], zorder=3)
    ax.set_xticks(x, d["age_group"], rotation=60, fontsize=7.5)
    ax.set_title(s, fontsize=10, loc="left", color=ps.TEXT, fontweight="bold")
    ax.tick_params(length=0, labelsize=8)
for ax in bottom:
    ax.set_xlabel("Age group")
for ax in axes[:, 0]:
    ax.set_ylabel("Annual % change")
fig.suptitle("Local drifts: annual change of the death rate within each age group, Brazil", x=0.01, ha="left",
             fontsize=14, fontweight="bold", color=ps.TEXT)
fig.text(0.01, 0.958, f"Age-period-cohort models, periods {summ['periods'].iloc[0]} · bars: 95% CI · "
         "dashed: net drift", fontsize=9.5, color=ps.TEXT2)
fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig(sm.output.local, dpi=ps.DPI)
plt.close(fig)
# </figure>
