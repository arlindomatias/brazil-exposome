"""Figures of the Painel-Oncologia analysis (Snakemake script).

- painel_cases_by_month_malignant / _other: SUS cases by month of diagnosis, Brazil: malignant cases per day
  (monthly count / days in the month), and the other categories per month (C44 and C73, uncertain behaviour,
  in situ);
- painel_stl_decomposition_<first>_<last>: STL decomposition of malignant cases per day, one figure per period of
  config `painel.stl.periods`;
- painel_mortality_case_ratio: death ASR / SUS case ASR per site, Brazil and regions (analysis period);
- painel_time_to_treatment: share treated within 60 days per year and region, and the distribution of the
  time to first treatment per site (Brazil, analysis period);
- painel_stage: stage at first chemotherapy or radiotherapy per site (Brazil, analysis period).
Reads data/painel_cases_month.tsv, results/painel_asr.tsv, results/painel_time_to_treatment.tsv,
results/painel_time_to_treatment_summary.tsv, results/painel_stage.tsv and results/painel_stl_monthly.tsv.
"""
import calendar
import os
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "mortality"))
import plot_style as ps  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

ps.apply()
first, last = sm.config["painel"]["first_year"], sm.config["painel"]["last_year"]
period = f"{first}–{last}"
REGIONS = ["North", "Northeast", "Southeast", "South", "Center-West"]
REGION_COLOUR = ps.REGION_COLOURS
SEQ = ["#cfe2f8", "#8dbbee", "#4f93e3", "#1f63b5", "#123d70"]   # one hue, light -> dark (ordered classes)

# <figure name="painel_cases_by_month_malignant">
# Monthly cases by category, Brazil; the last calendar year in the files is partial and left out.
# Two figures: malignant cases alone, and the other categories (much smaller counts) on their own scale.
m = pd.read_csv(sm.input.month, sep="\t")
m = m[m["year"] < m["year"].max()]
m = m.groupby(["year", "month", "category"], as_index=False)["cases"].sum()
m["date"] = pd.to_datetime(dict(year=m["year"], month=m["month"], day=15))
m["days"] = [calendar.monthrange(y, mo)[1] for y, mo in zip(m["year"], m["month"])]
SUBTITLE = "Painel-Oncologia: one case = SUS card + ICD-10 code, diagnosed by pathology and/or treated in the SUS"


def monthly_cases(cats, title, subtitle, output, legend, per_day=False):
    """Line per category, analysis period shaded, May 2018 recording change marked; per_day: count / days."""
    fig, ax = plt.subplots(figsize=(11, 4.8))
    ax.axvspan(pd.Timestamp(first, 1, 1), pd.Timestamp(last, 12, 31), color="#f2f2f2", zorder=0)
    ax.text(pd.Timestamp(first, 1, 15), 0.98, f"analysis period {period}", transform=ax.get_xaxis_transform(),
            fontsize=8.5, color=ps.TEXT2, va="top")
    for cat, lab, colour in cats:
        s = m[m["category"] == cat].sort_values("date")
        ax.plot(s["date"], s["cases"] / s["days"] if per_day else s["cases"], color=colour, linewidth=1.8, label=lab)
    ax.axvline(pd.Timestamp(2018, 5, 17), color=ps.REFERENCE, linewidth=1, linestyle=(0, (3, 2)))
    ax.annotate("May 2018: pathology of every\nsite enters the Painel", xy=(pd.Timestamp(2018, 5, 17), 0.62),
                xycoords=("data", "axes fraction"), xytext=(-8, 0), textcoords="offset points", ha="right",
                fontsize=8.5, color=ps.TEXT2)
    ax.yaxis.set_major_formatter(ps.THOUSANDS)
    ax.set_ylim(bottom=0)
    ax.set_ylabel("Cases per day" if per_day else "Cases per month")
    if legend:
        ax.legend(frameon=False, fontsize=8.5, loc="upper left", bbox_to_anchor=(0, -0.1), ncol=3)
    ps.title(ax, title, subtitle)
    fig.tight_layout()
    fig.savefig(output, dpi=ps.DPI)
    plt.close(fig)


monthly_cases([("malignant", "Malignant", ps.TEXT)],
              "SUS malignant cancer cases per day by month of diagnosis, Brazil",
              "Monthly cases ÷ days in the month · malignant (law 12.732): C00–C97 except C44 and C73 · "
              "Painel-Oncologia, SUS",
              sm.output.month_malignant, legend=False, per_day=True)
# </figure>

# <figure name="painel_stl_decomposition">
# Three stacked panels sharing the time axis: data + trend, seasonal effect (%), remainder (%); one figure per period
call = pd.read_csv(sm.input.stl, sep="\t")
for (pf_, pl_), out_png in zip(sm.config["painel"]["stl"]["periods"], sm.output.stl):
    c = call[call["period"] == f"{pf_}-{pl_}"].copy()
    c["date"] = pd.to_datetime(dict(year=c["year"], month=c["month"], day=15))
    fig, axes = plt.subplots(3, 1, figsize=(11, 8.2), sharex=True, gridspec_kw={"height_ratios": [2.2, 1, 1]})
    ax = axes[0]
    ax.plot(c["date"], c["observed"], color=ps.PALETTE[0], linewidth=1.4, alpha=0.7, marker="o", markersize=3,
            label="Cases per day")
    ax.plot(c["date"], c["trend"], color=ps.TEXT, linewidth=2.2, label="Trend")
    ax.set_ylim(0, c["observed"].max() * 1.1)
    ax.yaxis.set_major_formatter(ps.THOUSANDS)
    ax.set_ylabel("Cases per day")
    ax.legend(frameon=False, loc="lower right", labelcolor=ps.TEXT)
    note = ("breast and cervix by pathology, other sites via treatment" if pl_ < 2018
            else "seasonal and remainder as % of the trend")
    ps.title(ax, f"STL decomposition of SUS malignant cancer cases per day, Brazil, {pf_}–{pl_}",
             "Painel-Oncologia, month of diagnosis · cases ÷ days in the month · STL on the log, robust · " + note)
    ax = axes[1]
    ax.axhline(0, color=ps.REFERENCE, linewidth=0.8)
    ax.plot(c["date"], c["seasonal_pct"], color=ps.PALETTE[0], linewidth=1.4, marker="o", markersize=3)
    ax.set_ylabel("Season (%)")
    ax = axes[2]
    ax.axhline(0, color=ps.REFERENCE, linewidth=0.8)
    ax.vlines(c["date"], 0, c["remainder_pct"], color=ps.TEXT2, linewidth=2)
    low = c[c["robust_weight"] < 0.5]
    ax.scatter(low["date"], low["remainder_pct"], s=16, color=ps.PALETTE[7], zorder=3,
               label="Down-weighted by the robust fit (weight < 0.5)")
    ax.set_ylabel("Remainder (%)")
    ax.legend(frameon=False, loc="lower right", labelcolor=ps.TEXT, fontsize=9)
    ax.set_xlabel("Month of diagnosis")
    for a in axes:
        a.set_xlim(pd.Timestamp(pf_, 1, 1), pd.Timestamp(pl_, 12, 31))
        a.tick_params(length=0)
    fig.tight_layout()
    fig.savefig(out_png, dpi=ps.DPI)
    plt.close(fig)
# </figure>

# <figure name="painel_cases_by_month_other">
monthly_cases([("C44 and C73", "Non-melanoma skin (C44) and thyroid (C73)", ps.PALETTE[0]),
               ("uncertain behaviour", "Uncertain behaviour (D37–D48)", ps.PALETTE[1]),
               ("in situ", "In situ (D00–D09)", ps.PALETTE[2])],
              "SUS cases per month by date of diagnosis, other categories, Brazil",
              SUBTITLE, sm.output.month_other, legend=True)
# </figure>

# <figure name="painel_mortality_case_ratio">
# Dot plot: one row per site (sorted by the Brazil ratio), one dot per region, Brazil as a black bar
a = pd.read_csv(sm.input.asr, sep="\t")
a = a[a["period"] == period]
br = a[a["area"] == "Brazil"].set_index("site")["mortality_case_ratio"].sort_values()
fig, ax = plt.subplots(figsize=(9, 6))
y = np.arange(len(br))
ax.axvline(1, color=ps.REFERENCE, linewidth=1)
for i, site in enumerate(br.index):
    v = a[(a["site"] == site) & (a["area"] != "Brazil")]["mortality_case_ratio"]
    ax.plot([v.min(), v.max()], [i, i], color=ps.GRID, linewidth=3, solid_capstyle="round", zorder=1)
for region in REGIONS:
    v = a[a["area"] == region].set_index("site").reindex(br.index)["mortality_case_ratio"]
    ax.scatter(v, y, s=46, color=REGION_COLOUR[region], edgecolor="white", linewidth=1, zorder=3, label=region)
ax.scatter(br, y, marker="|", s=260, color=ps.TEXT, linewidth=2.2, zorder=4, label="Brazil")
for i, v in enumerate(br):
    ax.text(v, i + 0.32, f"{v:.2f}", ha="center", fontsize=8, color=ps.TEXT)
ax.set_xscale("log")
ticks = [0.2, 0.3, 0.5, 1, 2, 3, 4]
ax.set_xticks(ticks, [f"{t:g}" for t in ticks])
ax.minorticks_off()
ax.set_yticks(y, br.index)
ax.grid(axis="y", visible=False)
ax.grid(axis="x", color=ps.GRID)
ax.tick_params(length=0)
ax.set_xlabel("Death ASR / SUS case ASR (log scale)")
ax.text(1.03, -0.9, "more deaths than SUS cases →", fontsize=8.5, color=ps.TEXT2)
ax.text(0.97, -0.9, "← fewer deaths than SUS cases", fontsize=8.5, color=ps.TEXT2, ha="right")
ax.set_ylim(-1.3, len(br) - 0.4)
ax.legend(frameon=False, fontsize=8.5, loc="upper left", bbox_to_anchor=(1.0, 1.0))
ps.title(ax, f"Cancer deaths relative to SUS-diagnosed cases, {period}",
         "Age-standardised rates (Segi–Doll); deaths: SIM (all deaths); cases: Painel-Oncologia (SUS only)")
fig.tight_layout()
fig.savefig(sm.output.ratio, dpi=ps.DPI)
plt.close(fig)
# </figure>

# <figure name="painel_time_to_treatment">
# Left: % of treated cases treated within 60 days, per year and region. Right: time to treatment per site
t = pd.read_csv(sm.input.delay_summary, sep="\t")
d = pd.read_csv(sm.input.delay, sep="\t")
d = d[d["year"].between(first, last)]
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5.6), gridspec_kw=dict(width_ratios=[1, 1.35]))
yr = t[(t["site"] == "All cancers") & (t["period"] != period)].assign(year=lambda x: x["period"].astype(int))
for area in REGIONS + ["Brazil"]:
    s = yr[yr["area"] == area].sort_values("year")
    colour = ps.TEXT if area == "Brazil" else REGION_COLOUR[area]
    ax1.plot(s["year"], s["pct_within_60"], color=colour, linewidth=2.4 if area == "Brazil" else 1.8,
             marker="o", markersize=4, label=area)
ax1.set_xticks(range(first, last + 1))
ax1.set_ylim(0, 100)
ax1.set_ylabel("% of treated cases")
ax1.legend(frameon=False, fontsize=8.5, loc="lower left", ncol=2)
ps.title(ax1, "Treated within 60 days of diagnosis", "Malignant cases with a first treatment recorded, all sites")

classes = ["0-30", "31-60", "61-90", "91-180", "> 180"]
sites = [s for s in sm.config["asr"]["sites"] if s != "All cancers"]
rows = {}
for s in ["All cancers"] + sites:
    codes = sm.config["asr"]["sites"][s]
    sel = d if codes == "ALL" else d[d["code"].isin(codes)]
    by = sel.groupby("days")["cases"].sum()
    treated = by.reindex(classes + ["before diagnosis (> 90 days)"]).fillna(0).sum()
    rows[s] = 100 * by.reindex(classes).fillna(0) / treated
share = pd.DataFrame(rows).T
order = share.loc[sites].assign(w60=lambda x: x["0-30"] + x["31-60"]).sort_values("w60").index.tolist()
order = order + ["All cancers"]
left = np.zeros(len(order))
for c, colour in zip(classes, SEQ):
    v = share.loc[order, c].to_numpy()
    ax2.barh(order, v, left=left, color=colour, edgecolor="white", linewidth=1, height=0.72,
             label=c.replace("-", "–") + " days")
    left += v
for i, s in enumerate(order):
    w60 = share.loc[s, "0-30"] + share.loc[s, "31-60"]
    ax2.text(w60, i, f"{w60:.0f}%", ha="right", va="center", fontsize=8, color=ps.TEXT, fontweight="bold")
ax2.set_axisbelow(True)
ax2.set_xlim(0, 100)
ax2.grid(axis="y", visible=False)
ax2.grid(axis="x", color=ps.GRID)
ax2.tick_params(length=0)
ax2.set_xlabel("% of treated cases")
ax2.legend(frameon=False, fontsize=8.5, loc="upper left", bbox_to_anchor=(0, -0.1), ncol=5)
ps.title(ax2, f"Time from diagnosis to first treatment, Brazil, {period}",
         "Label: % treated within 60 days (law 12.732)")
fig.tight_layout()
fig.savefig(sm.output.delay, dpi=ps.DPI)
plt.close(fig)
# </figure>

# <figure name="painel_stage">
# Stage at the first chemotherapy or radiotherapy (staged cases only), Brazil, sites sorted by stage III-IV
st = pd.read_csv(sm.input.stage, sep="\t")
st = st[(st["area"] == "Brazil") & (st["staged"] >= 500)].set_index("site")
order = st.drop(index="All cancers", errors="ignore").sort_values("pct_stage_III_IV").index.tolist()
order = order + (["All cancers"] if "All cancers" in st.index else [])
cols = [("pct_stage_0_I", "0–I"), ("pct_stage_II", "II"), ("pct_stage_III", "III"), ("pct_stage_IV", "IV")]
fig, ax = plt.subplots(figsize=(9, 5.2))
left = np.zeros(len(order))
for (c, lab), colour in zip(cols, SEQ[1:]):
    v = st.loc[order, c].to_numpy()
    ax.barh(order, v, left=left, color=colour, edgecolor="white", linewidth=1, height=0.72, label=f"Stage {lab}")
    left += v
for i, s in enumerate(order):
    ax.text(101, i, f"{st.loc[s, 'pct_stage_III_IV']:.0f}% III–IV  (n = {st.loc[s, 'staged']:,.0f})",
            va="center", fontsize=8, color=ps.TEXT2)
ax.set_xlim(0, 100)
ax.set_axisbelow(True)
ax.grid(axis="y", visible=False)
ax.grid(axis="x", color=ps.GRID)
ax.tick_params(length=0)
ax.set_xlabel("% of staged cases")
ax.legend(frameon=False, fontsize=8.5, loc="upper left", bbox_to_anchor=(0, -0.1), ncol=4)
ps.title(ax, f"Stage at first chemotherapy or radiotherapy, Brazil, {period}",
         "Painel-Oncologia; surgery carries no stage and is left out")
fig.tight_layout()
fig.savefig(sm.output.stage, dpi=ps.DPI, bbox_inches="tight")
plt.close(fig)
# </figure>
