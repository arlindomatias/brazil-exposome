"""Dementia and Alzheimer change ExWAS next to control outcomes (Snakemake script).

User request 2026-12-06 ("controles negativos"): the socioeconomic RRs of the change of dementia and Alzheimer could be
the general catching-up of registration, certification and SUS access in poorer municipalities. Control outcomes
outside the neurological set (config `outcomes.negative_controls`, ages 60+: all causes, all defined causes, ischaemic
heart disease, cancer, external causes / injuries; plus stroke from `outcomes.definitions`) are fitted with the same
change model, periods, adjuster and exposome (rules exwas_outcomes_change_controls). A generic artefact would give the
controls the same RRs; a dementia-specific process would not.

For each source (deaths, SUS admissions), case (params.cases) and control (params.controls):
- corr_log_rr: Pearson correlation of the log RR over all exposures;
- case_marked: exposures marked for the case; control_marked_same: of these, marked for the control in the same
  direction; ratio_log_rr: median over the case-marked exposures of log RR(control) / log RR(case) (1 = as strong,
  0 = nothing, < 0 = opposite).
Outputs: results/.../exwas_negative_controls.tsv (that summary), exwas_negative_controls_rr.tsv (source, outcome,
exposure, label, rr, rr_lo, rr_hi, q_bh, marked) and plots/.../exwas_negative_controls.png (RR and 95% CI of the
exposures marked for dementia or Alzheimer in either source, one panel per source).
"""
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
import plot_style as ps  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()
cases, controls = list(sm.params.cases), list(sm.params.controls)
labels = {k: v["label"] for k, v in sm.config["outcomes"]["definitions"].items()}
labels.update({k: v["label"] for k, v in sm.config["outcomes"]["negative_controls"].items()})
COLS = ["outcome", "exposure", "label", "rr", "rr_lo", "rr_hi", "q_bh", "marked"]
SOURCES = {"deaths": ("Deaths (SIM), 2000-2010 -> 2015-2019", sm.input.deaths, sm.input.deaths_controls),
           "admissions": ("SUS admissions (SIH), 2008-2010 -> 2015-2019", sm.input.admissions,
                          sm.input.admissions_controls)}

parts = []
for src, (_, main, ctrl) in SOURCES.items():
    t = pd.concat([pd.read_csv(main, sep="\t"), pd.read_csv(ctrl, sep="\t")])
    t = t[~t["baseline"].astype(bool) & t["outcome"].isin(cases + controls)]
    parts.append(t[COLS].assign(source=src))
R = pd.concat(parts)
R["marked"] = R["marked"].astype(bool)
R[["source"] + COLS].to_csv(sm.output.rr, sep="\t", index=False, float_format="%.5g")

rows = []
for src in SOURCES:
    s = R[R["source"] == src]
    w = s.pivot_table(index="exposure", columns="outcome", values="rr")
    mk = s.pivot_table(index="exposure", columns="outcome", values="marked", aggfunc="first")
    for c in cases:
        hit = mk.index[mk[c].astype(bool)]
        for k in [k for k in controls if k in w.columns]:
            ok = w[[c, k]].dropna()
            lc, lk = np.log(ok[c]), np.log(ok[k])
            h = [e for e in hit if e in ok.index]
            same = [e for e in h if bool(mk.loc[e, k]) and np.sign(np.log(w.loc[e, k])) == np.sign(np.log(w.loc[e, c]))]
            rows.append(dict(source=src, case=c, control=k, control_label=labels[k], exposures=len(ok),
                             corr_log_rr=np.corrcoef(lc, lk)[0, 1], case_marked=len(h), control_marked_same=len(same),
                             ratio_log_rr=float(np.median(np.log(w.loc[h, k]) / np.log(w.loc[h, c]))) if h else np.nan,
                             control_marked_total=int(mk[k].astype(bool).sum())))
            r = rows[-1]
            print(f"{src} {c} vs {k}: r = {r['corr_log_rr']:.2f}, case marked {r['case_marked']}, control marked same "
                  f"{r['control_marked_same']} (control marked in all {r['control_marked_total']}), median log-RR ratio "
                  f"{r['ratio_log_rr']:.2f}", file=sys.stderr)
S = pd.DataFrame(rows)
S.to_csv(sm.output.table, sep="\t", index=False, float_format="%.4g")

# <figure name="exwas_negative_controls">
show = list(dict.fromkeys(R.loc[R["outcome"].isin(cases) & R["marked"]].sort_values("rr")["exposure"]))
lab = R.drop_duplicates("exposure").set_index("exposure")["label"]
order = cases + controls
CASE_COL = {"dementia": "#BB0103", "alzheimer": "#F4A261"}
CTRL_COL = ["#1207A3", "#1982C4", "#6A4C93", "#8AC926", "#555555", "#A0A0A0"]
colour = {**CASE_COL, **dict(zip(controls, CTRL_COL))}
marker = {o: ("o" if o in cases else "s") for o in order}
n, k = len(show), len(order)
fig, axes = plt.subplots(1, 2, figsize=(13.5, 0.62 * n + 2.6), sharey=True)
fmt = FuncFormatter(lambda v, _: f"{v:g}")
for ax, (src, (title, _, _)) in zip(axes, SOURCES.items()):
    s = R[R["source"] == src].set_index(["outcome", "exposure"])
    for j, o in enumerate(order):
        off = (j - (k - 1) / 2) * 0.62 / k
        for i, e in enumerate(show):
            if (o, e) not in s.index:
                continue
            r = s.loc[(o, e)]
            y = i + off
            ax.plot([r["rr_lo"], r["rr_hi"]], [y, y], color=colour[o], lw=0.9, alpha=0.9)
            ax.scatter(r["rr"], y, s=20, marker=marker[o], color=colour[o] if r["marked"] else "white",
                       edgecolors=colour[o], linewidths=0.9, zorder=3)
    ax.axvline(1, color=ps.REFERENCE, lw=0.8)
    for i in range(n):
        if i % 2 == 0:
            ax.axhspan(i - 0.5, i + 0.5, color="#F3F3F3", zorder=0, lw=0)
    ax.set_xscale("log")
    ax.xaxis.set_major_formatter(fmt)
    ax.xaxis.set_minor_formatter(fmt)
    ax.tick_params(axis="x", labelsize=7, which="both")
    ax.set_xlabel("RR per SD of the exposure (change of O/E between the periods)", fontsize=8.5)
    ax.set_title(title, fontsize=10, color=ps.TEXT, loc="left")
    ax.grid(False)
    ax.set_ylim(n - 0.5, -0.5)
axes[0].set_yticks(range(n))
axes[0].set_yticklabels([textwrap.fill(lab[e], 34) for e in show], fontsize=8)
handles = [Line2D([], [], marker=marker[o], color=colour[o], lw=0.9, markersize=5, label=textwrap.fill(labels[o], 30))
           for o in order]
H = fig.get_size_inches()[1]
fig.legend(handles=handles, loc="upper left", ncol=4, frameon=False, fontsize=7.5,
           bbox_to_anchor=(0.005, 1 - 0.62 / H))
fig.suptitle("Change ExWAS of dementia and Alzheimer next to control outcomes", x=0.01, y=1 - 0.08 / H, ha="left",
             fontsize=12.5, fontweight="bold", color=ps.TEXT)
fig.text(0.01, 1 - 0.42 / H, "Exposures marked for dementia or Alzheimer in either source · circles = cases, squares = "
         "controls (ages 60+, stroke all ages) · filled = marked (q < 0.05 and RR >= 1.1 or <= 1/1.1) · "
         "mean 2000-2010 exposome", fontsize=8, color=ps.TEXT2)
fig.tight_layout(rect=(0, 0, 1, 1 - 1.45 / H))
fig.savefig(sm.output.figure, dpi=ps.DPI)
plt.close(fig)
# </figure>
