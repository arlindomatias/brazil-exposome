"""Age-period-cohort figures of the outcomes (Snakemake script).

One row per series, four columns: local drifts by age group (annual % change, net drift as a dashed line), period
rate ratio, cohort rate ratio (NCI convention: curvature + net drift, relative to the middle level; log scale) and the
longitudinal age curve (rate per 100,000, log scale). `areas`: Brazil and regions, both sexes; `sex`: Brazil, both
sexes, men and women. Shaded bands = 95% CI (Brazil / both sexes only, to keep the panels readable).
Reads results/<group>/apc_*.tsv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, str(Path(sm.input.style).parent))
import plot_style as ps  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
sys.path.insert(0, sm.scriptdir)
import source as osrc  # noqa: E402

ps.apply()
ocfg = osrc.load(sm)   # deaths, or SUS admissions (params.source; admissions_apc_*)
T = ocfg["text"]
summ = osrc.read(sm.input.summary, ocfg)
local = osrc.read(sm.input.local, ocfg)
cohort = osrc.read(sm.input.cohort, ocfg)
period = osrc.read(sm.input.period, ocfg)
agec = osrc.read(sm.input.age, ocfg)
series = list(dict.fromkeys(summ["series"]))
labels = summ.drop_duplicates("series").set_index("series")["label"]
ages, periods = summ["ages"].iloc[0], summ["periods"].iloc[0]
fmt = FuncFormatter(lambda v, _: f"{v:g}")


def log_axis(ax):
    ax.set_yscale("log")
    ax.yaxis.set_major_locator(LogLocator(base=10, subs=(1, 2, 5)))
    ax.yaxis.set_major_formatter(fmt)
    ax.yaxis.set_minor_formatter(NullFormatter())


def figure(groups, output, title, subtitle):
    """groups: list of (area, sex, colour, legend label); the first one gets the CI bands."""
    cols = ["Local drift (% per year)", "Period rate ratio", "Cohort rate ratio", "Age curve (per 100,000)"]
    fig, axes = plt.subplots(len(series), 4, figsize=(14, 2.7 * len(series) + 1.4))
    for i, s in enumerate(series):
        for g, (area, sex, colour, _) in enumerate(groups):
            sel = lambda t: t[(t["series"] == s) & (t["area"] == area) & (t["sex"] == sex)]  # noqa: E731
            if sel(summ).empty:   # not fitted (fewer than outcomes.apc.min_deaths deaths)
                continue
            lw, band = (2.2, True) if g == 0 else (1.5, False)
            parts = [(sel(local), "age_start", "local_drift"), (sel(period), "period_start", "rr"),
                     (sel(cohort), "cohort", "rr"), (sel(agec), "age_start", "rate")]
            for j, (t, x, y) in enumerate(parts):
                ax = axes[i, j]
                ax.plot(t[x], t[y], color=colour, linewidth=lw, marker="o", markersize=3, zorder=3 + (g == 0))
                if band:
                    ax.fill_between(t[x], t["lo"], t["hi"], color=colour, alpha=0.12, linewidth=0, zorder=1)
            nd = summ[(summ["series"] == s) & (summ["area"] == area) & (summ["sex"] == sex)]["net_drift"]
            axes[i, 0].axhline(float(nd.iloc[0]), color=colour, linewidth=0.9, linestyle="--", alpha=0.8, zorder=2)
        axes[i, 0].axhline(0, color=ps.REFERENCE, linewidth=0.9, zorder=1)
        for j in (1, 2):
            axes[i, j].axhline(1, color=ps.REFERENCE, linewidth=0.9, zorder=1)
            log_axis(axes[i, j])
        log_axis(axes[i, 3])
        # out of the layout: a long outcome label would otherwise widen its column (wide gaps between the panels);
        # its height is reserved by h_pad in tight_layout below
        axes[i, 0].text(0, 1.16, labels[s], transform=axes[i, 0].transAxes, fontsize=10.5, fontweight="bold",
                        color=ps.TEXT, va="bottom").set_in_layout(False)
        for j, ax in enumerate(axes[i]):
            ax.set_title(cols[j], fontsize=9, color=ps.TEXT2, loc="left", fontweight="normal", pad=4)
            ax.tick_params(length=0, labelsize=8)
            ax.grid(True, which="major", axis="y")
    a0 = sorted(local["age_start"].unique())
    p0 = sorted(period["period_start"].unique())
    c0 = sorted(cohort["cohort"].unique())
    for ax in axes[:, 0].tolist() + axes[:, 3].tolist():
        ax.set_xticks(a0, [f"{a}–{a + 4}" for a in a0], fontsize=7)
    for ax in axes[:, 1]:
        ax.set_xticks(p0, [f"{p}–{str(p + 4)[2:]}" for p in p0], fontsize=7)
    for ax in axes[:, 2]:
        ax.set_xticks(c0[::2], [str(c) for c in c0[::2]], fontsize=7)
    handles = [Line2D([], [], color=c, marker="o", markersize=4, linewidth=2, label=l) for _, _, c, l in groups]
    fig.legend(handles=handles, loc="upper left", ncol=len(groups), frameon=False, fontsize=9,
               bbox_to_anchor=(0.005, 0.974))
    fig.suptitle(title, x=0.01, y=0.997, ha="left", fontsize=13, fontweight="bold", color=ps.TEXT)
    fig.text(0.01, 0.978, subtitle, fontsize=9, color=ps.TEXT2)
    fig.tight_layout(rect=(0, 0, 1, 0.95 - 0.25 / fig.get_figheight()), h_pad=3.6, w_pad=1.2)
    fig.savefig(output, dpi=ps.DPI)
    plt.close(fig)


sub = (f"Ages {ages}, periods {periods} (5-year) · Poisson APC, NCI estimable functions · rate ratios relative to the "
       "middle period / cohort (curvature + net drift) · dashed: net drift · band: 95% CI of the first group")

# <figure name="apc_effects">
figure([("Brazil", "all", ps.TEXT, "Brazil")] + [(r, "all", c, r) for r, c in ps.REGION_COLOURS.items()],
       sm.output.areas, f"Age-period-cohort effects on {T['rate']}s ({T['system']}), Brazil and regions, both sexes", sub)
# </figure>

# <figure name="apc_effects_sex">
figure([("Brazil", "all", ps.TEXT, "Both sexes"), ("Brazil", "male", ps.PALETTE[0], "Men"),
        ("Brazil", "female", ps.PALETTE[1], "Women")],
       sm.output.sex, f"Age-period-cohort effects on {T['rate']}s ({T['system']}), Brazil, by sex", sub)
# </figure>
print("figures written", file=sys.stderr)
