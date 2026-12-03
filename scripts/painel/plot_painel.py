"""Figures of the Painel-Oncologia analysis (Snakemake script).

- painel_cases_by_month: SUS cancer cases per month by date of diagnosis, Brazil, by category;
- painel_mortality_case_ratio: death ASR / SUS case ASR per site, Brazil and regions (analysis period);
- painel_time_to_treatment: share treated within 60 days per year and region, and the distribution of the
  time to first treatment per site (Brazil, analysis period);
- painel_stage: stage at first chemotherapy or radiotherapy per site (Brazil, analysis period).
Reads data/painel_cases_month.tsv, results/painel_asr.tsv, results/painel_time_to_treatment.tsv,
results/painel_time_to_treatment_summary.tsv and results/painel_stage.tsv.
"""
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
REGION_COLOUR = dict(zip(REGIONS, ps.PALETTE))
SEQ = ["#cfe2f8", "#8dbbee", "#4f93e3", "#1f63b5", "#123d70"]   # one hue, light -> dark (ordered classes)

# <figure name="painel_cases_by_month">
# Monthly cases by category, Brazil; the last calendar year in the files is partial and left out
m = pd.read_csv(sm.input.month, sep="\t")
m = m[m["year"] < m["year"].max()]
m = m.groupby(["year", "month", "category"], as_index=False)["cases"].sum()
m["date"] = pd.to_datetime(dict(year=m["year"], month=m["month"], day=15))
cats = [("malignant", "Malignant (law 12.732; C00–C97 except C44, C73)", ps.TEXT),
        ("C44 and C73", "Non-melanoma skin (C44) and thyroid (C73)", ps.PALETTE[0]),
        ("uncertain behaviour", "Uncertain behaviour (D37–D48)", ps.PALETTE[1]),
        ("in situ", "In situ (D00–D09)", ps.PALETTE[2])]
fig, ax = plt.subplots(figsize=(11, 4.8))
ax.axvspan(pd.Timestamp(first, 1, 1), pd.Timestamp(last, 12, 31), color="#f2f2f2", zorder=0)
ax.text(pd.Timestamp(first, 1, 15), 1.0, f"analysis period {period}", transform=ax.get_xaxis_transform(),
        fontsize=8.5, color=ps.TEXT2, va="top")
for cat, lab, colour in cats:
    s = m[m["category"] == cat].sort_values("date")
    ax.plot(s["date"], s["cases"], color=colour, linewidth=2 if cat == "malignant" else 1.6, label=lab)
ax.axvline(pd.Timestamp(2018, 5, 17), color=ps.REFERENCE, linewidth=1, linestyle=(0, (3, 2)))
ax.annotate("May 2018: pathology of every\nsite enters the Painel", xy=(pd.Timestamp(2018, 5, 17), 0.62),
            xycoords=("data", "axes fraction"), xytext=(-8, 0), textcoords="offset points", ha="right",
            fontsize=8.5, color=ps.TEXT2)
ax.yaxis.set_major_formatter(ps.THOUSANDS)
ax.set_ylim(bottom=0)
ax.set_ylabel("Cases per month")
ax.legend(frameon=False, fontsize=8.5, loc="upper left", bbox_to_anchor=(0, -0.1), ncol=2)
ps.title(ax, "SUS cancer cases per month by date of diagnosis, Brazil",
         "Painel-Oncologia: one case = SUS card + ICD-10 code, diagnosed by pathology and/or treated in the SUS")
fig.tight_layout()
fig.savefig(sm.output.month, dpi=200)
plt.close(fig)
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
fig.savefig(sm.output.ratio, dpi=200)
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
fig.savefig(sm.output.delay, dpi=200)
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
fig.savefig(sm.output.stage, dpi=200, bbox_inches="tight")
plt.close(fig)
# </figure>
