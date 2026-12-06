"""Figures of the change-ExWAS follow-up analyses (Snakemake script): exposure-response curves (spline vs linear) and
variance explained.

Inputs: nonlinear, curves (scripts/outcomes/exwas_change_nonlinear.py), variance
(scripts/outcomes/exwas_change_variance.py), exwas (the change ExWAS table), style; params.source.
Outputs:
- curves: one panel per exposure, outcomes of `outcomes.nonlinear.curve_outcomes`; exposures marked in the ExWAS for
  any of them, then the most non-linear (largest delta QAIC) up to 16 panels. x = percentile of the exposure among the
  municipalities (raw values at the 10th, 50th and 90th percentiles under the title), y = RR of the change relative to
  the median municipality (log scale); spline with 95% CI band, linear dashed.
- variance: (A) cross-validated R2 (random folds) of State + adjuster, Exposome and Exposome + state + adjuster per
  outcome, in-sample R2 as a tick and leave-one-state-out R2 of the exposome as a diamond; (B) for the curve outcomes,
  cross-validated gain over State + adjuster of the 10 best single exposures and R2 of each exposome group alone.
"""
import os
import sys
import textwrap
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, str(Path(sm.input.style).parent))
sys.path.insert(0, sm.scriptdir)
import plot_style as ps  # noqa: E402
import source as osrc  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()
cfg = osrc.load(sm)
T = cfg["text"]
labels = {k: v["label"] for k, v in cfg["definitions"].items()}
COUT = list(cfg["nonlinear"]["curve_outcomes"])
(p1a, p1b), (p2a, p2b) = [(int(a), int(b)) for a, b in cfg["change"]["periods"]]
SRC = "deaths (SIM)" if cfg["source"] == "deaths" else "SUS admissions (SIH)"
COL = {COUT[0]: "#BB0103", **({COUT[1]: "#1207A3"} if len(COUT) > 1 else {})}
nl = pd.read_csv(sm.input.nonlinear, sep="\t")
cv = pd.read_csv(sm.input.curves, sep="\t")
ex = pd.read_csv(sm.input.exwas, sep="\t")
ex = ex[~ex["baseline"].astype(bool)]
short = nl.drop_duplicates("exposure").set_index("exposure")["label"]
fmt = FuncFormatter(lambda v, _: f"{v:g}")


def fmtv(v):
    return f"{v:.3g}" if abs(v) < 1000 else f"{v:,.0f}"


# <figure name="exwas_change_nonlinear">
marked = ex[ex["outcome"].isin(COUT) & ex["marked"]].sort_values("rr")["exposure"].tolist()
more = nl[nl["outcome"].isin(COUT) & nl["nonlinear"]].sort_values("delta_qaic", ascending=False)["exposure"].tolist()
show = list(dict.fromkeys(marked + more))[:16]
n_marked = len([e for e in dict.fromkeys(marked) if e in show])
NC = 4
NR = max(1, -(-len(show) // NC))
fig, axes = plt.subplots(NR, NC, figsize=(3.6 * NC, 3.0 * NR + 1.5), squeeze=False)
for ax in axes.flat[len(show):]:
    ax.set_visible(False)
for ax, e in zip(axes.flat, show):
    for o in COUT:
        s = cv[(cv["outcome"] == o) & (cv["exposure"] == e) & (cv["model"] == "spline")]
        lin = cv[(cv["outcome"] == o) & (cv["exposure"] == e) & (cv["model"] == "linear")]
        if s.empty:
            continue
        ax.fill_between(s["percentile"], s["rr_lo"], s["rr_hi"], color=COL[o], alpha=0.15, lw=0)
        ax.plot(s["percentile"], s["rr"], color=COL[o], lw=1.4)
        ax.plot(lin["percentile"], lin["rr"], color=COL[o], lw=0.9, ls="--")
    ax.axhline(1, color=ps.REFERENCE, lw=0.7)
    ax.set_yscale("log")
    ax.yaxis.set_major_formatter(fmt)
    ax.yaxis.set_minor_formatter(fmt)
    ax.tick_params(labelsize=6.5, which="both", length=0)
    ax.set_xlim(0, 100)
    r = cv[(cv["exposure"] == e) & (cv["model"] == "spline")].drop_duplicates("percentile").set_index("percentile")
    vals = " · ".join(f"P{p:g} {fmtv(r.loc[p, 'value'])}" for p in (10, 50, 90) if p in r.index)
    flags = []
    for o in COUT:
        q = nl[(nl["outcome"] == o) & (nl["exposure"] == e)]
        if not q.empty:
            flags.append(f"ΔQAIC {q['delta_qaic'].iloc[0]:.0f}" + ("*" if q["nonlinear"].iloc[0] else ""))
    ax.set_title(f"{textwrap.fill(short.get(e, e), 32)}\n{vals}\n{' / '.join(flags)}", fontsize=7.5,
                 color=ps.TEXT, loc="left")
    ax.grid(False)
for ax in axes[-1]:
    ax.set_xlabel("Percentile of the exposure", fontsize=7.5)
for ax in axes[:, 0]:
    ax.set_ylabel("RR of the change vs median", fontsize=7.5)
H = fig.get_size_inches()[1]
handles = [Line2D([], [], color=COL[o], lw=1.4, label=labels[o]) for o in COUT] + [
    Line2D([], [], color=ps.TEXT2, lw=1.4, label="spline (95% CI)"),
    Line2D([], [], color=ps.TEXT2, lw=0.9, ls="--", label="linear (ExWAS)")]
fig.legend(handles=handles, loc="upper left", ncol=4, frameon=False, fontsize=8, bbox_to_anchor=(0.005, 1 - 0.62 / H))
fig.suptitle(f"Change ExWAS, {SRC}: exposure-response shape", x=0.01, y=1 - 0.08 / H, ha="left", fontsize=12.5,
             fontweight="bold", color=ps.TEXT)
fig.text(0.01, 1 - 0.40 / H, f"Change {p1a}-{p1b} -> {p2a}-{p2b} · natural cubic spline (df {cfg['nonlinear']['df']}) "
         f"vs linear, same model as the ExWAS · ΔQAIC = QAIC linear - spline; * non-linear (q < 0.05 and ΔQAIC > "
         f"{cfg['nonlinear']['delta_qaic']}) · first {n_marked} panels: marked in the ExWAS, then the most non-linear", fontsize=8,
         color=ps.TEXT2)
fig.tight_layout(rect=(0, 0, 1, 1 - 0.95 / H))
fig.savefig(sm.output.curves, dpi=ps.DPI)
plt.close(fig)
# </figure>

# <figure name="exwas_change_variance">
va = pd.read_csv(sm.input.variance, sep="\t")
outs = [o for o in labels if o in set(va["outcome"])]
MAIN = [("State + adjuster", "#9c9c9c"), ("Exposome", "#1982C4"), ("Exposome + state + adjuster", "#1207A3")]
fig = plt.figure(figsize=(14, max(6.5, 0.48 * len(outs) + 3)))
gA = fig.add_gridspec(1, 2, width_ratios=[1.15, 1], wspace=0.55, left=0.17, right=0.98, top=0.78, bottom=0.08)
ax = fig.add_subplot(gA[0])
h = 0.8 / len(MAIN)
XMIN = -0.4   # sparse outcomes: tiny rho_null, cross-validated R2 far below 0 (overfitting); bars cut here, value written
for j, (setn, c) in enumerate(MAIN):
    for i, o in enumerate(outs):
        t = va[(va["outcome"] == o) & (va["set"] == setn) & (va["added_to"].isna())].set_index("scheme")["r2"]
        y = i + (j - 1) * h
        if "random" in t:
            v = t["random"]
            ax.barh(y, max(v, XMIN), height=h * 0.9, color=c, hatch="///" if v < XMIN else None,
                    edgecolor="white" if v < XMIN else None, lw=0)
            if v < XMIN:
                ax.text(XMIN + 0.01, y, f"{v:.1f}", fontsize=5.5, va="center", color="white")
        if "in_sample" in t:
            ax.plot([t["in_sample"]] * 2, [y - h * 0.45, y + h * 0.45], color=ps.TEXT, lw=1.0)
        if "leave_one_state_out" in t:
            ax.scatter(max(t["leave_one_state_out"], XMIN), y, marker="D", s=14, color="white", edgecolors=c,
                       zorder=3)
ax.axvline(0, color=ps.TEXT, lw=0.7)
ax.set_xlim(XMIN, 1.02)
ax.set_yticks(range(len(outs)))
ax.set_yticklabels([textwrap.fill(labels[o], 34) for o in outs], fontsize=7.5)
ax.set_ylim(len(outs) - 0.5, -0.5)
ax.set_xlabel("Share of the extra-binomial variance of the change explained (R2)", fontsize=8)
ax.set_title("A  Cross-validated R2 by predictor set", fontsize=10, loc="left", color=ps.TEXT, pad=44)
ax.grid(axis="y", visible=False)
ax.legend(handles=[Line2D([], [], color=c, lw=6, label=s) for s, c in MAIN] + [
    Line2D([], [], color=ps.TEXT, lw=1, label="in sample"),
    Line2D([], [], marker="D", color="white", markeredgecolor=ps.TEXT2, ls="", label="exposome, leave one state out")],
    fontsize=7, frameon=False, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=3)
axb = fig.add_subplot(gA[1])
rows = []
for o in COUT:
    t = va[(va["outcome"] == o) & (va["scheme"] == "random")]
    g = t[t["kind"] == "group"].sort_values("r2", ascending=False)
    sgl = t[(t["kind"] == "single") & (t["added_to"] == "State + adjuster")].sort_values("r2", ascending=False).head(10)
    rows += [(o, "group", r.set.replace("Group: ", ""), r.r2) for r in g.itertuples()]
    rows += [(o, "single", short.get(r.set, r.set), r.r2) for r in sgl.itertuples()]
R = pd.DataFrame(rows, columns=["outcome", "kind", "name", "r2"])
names = list(dict.fromkeys(R.loc[R["kind"] == "group", "name"])) + ["—"] + list(
    dict.fromkeys(R.loc[R["kind"] == "single", "name"]))
hh = 0.8 / max(1, len(COUT))
for j, o in enumerate(COUT):
    for r in R[R["outcome"] == o].itertuples():
        i = names.index(r.name) if r.kind == "group" else names.index(r.name)
        axb.barh(i + (j - (len(COUT) - 1) / 2) * hh, r.r2, height=hh * 0.9, color=COL[o],
                 alpha=1 if r.kind == "single" else 0.55)
axb.axvline(0, color=ps.TEXT, lw=0.7)
axb.set_yticks(range(len(names)))
axb.set_yticklabels([textwrap.fill(n, 30) for n in names], fontsize=7.5)
axb.set_ylim(len(names) - 0.5, -0.5)
axb.set_xlabel("Cross-validated R2", fontsize=8)
axb.set_title("B  Exposome groups alone (above the line) and single\nexposures added to state + adjuster (gain)",
              fontsize=10, loc="left", color=ps.TEXT, pad=22)
axb.grid(axis="y", visible=False)
axb.legend(handles=[Line2D([], [], color=COL[o], lw=6, label=labels[o]) for o in COUT], fontsize=7, frameon=False,
           loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2)
fig.suptitle(f"Change ExWAS, {SRC}: variance of the change explained", x=0.01, y=0.985, ha="left", fontsize=12.5,
             fontweight="bold", color=ps.TEXT)
fig.text(0.01, 0.905, f"Change {p1a}-{p1b} -> {p2a}-{p2b} · beta-binomial R2 = 1 - rho(set) / rho(null) · "
         f"bars: {cfg['variance_explained']['folds']}-fold cross-validation · adjuster = {T['adjuster_change']}\nhatched: "
         f"R2 < {XMIN} (rare outcomes, little extra-binomial variance: the models overfit)",
         fontsize=8, color=ps.TEXT2)
fig.savefig(sm.output.variance, dpi=ps.DPI)
plt.close(fig)
# </figure>
print("written", file=sys.stderr)
