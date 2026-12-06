"""Figure of the change-ExWAS mixtures (quantile g-computation), deaths and SUS admissions (Snakemake script).

Inputs: mixtures / weights tables of both sources for the outcomes and the control outcomes
(scripts/outcomes/exwas_change_mixtures.py), style. Output: plots/.../exwas_mixtures.png
(top: psi RR per quartile of each set, one panel per set, rows = outcomes, deaths and admissions side by side;
bottom: weights of the socioeconomic set for params.weight_outcomes, deaths and admissions).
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
oc = sm.config["outcomes"]
labels = {k: v["label"] for k, v in oc["definitions"].items()}
labels.update({k: v["label"] for k, v in oc["negative_controls"].items()})
order = list(oc["definitions"]) + list(oc["negative_controls"])
SETS = list(oc["mixtures"]["sets"])
SET_TITLE = {"socioeconomic": "Socioeconomic deprivation", "health_care": "Less health-care supply",
             "environment": "Environment (climate, land use, air)", "exposome": "Whole exposome"}
SRC = {"deaths": ("Deaths 2000-2010 -> 2015-2019", "#BB0103"),
       "admissions": ("SUS admissions 2008-2010 -> 2015-2019", "#1207A3")}
mix = pd.concat([pd.read_csv(f, sep="\t").assign(source=s) for s, f in
                 [("deaths", sm.input.deaths), ("deaths", sm.input.deaths_controls),
                  ("admissions", sm.input.admissions), ("admissions", sm.input.admissions_controls)]])
wts = pd.concat([pd.read_csv(f, sep="\t").assign(source=s) for s, f in
                 [("deaths", sm.input.deaths_weights), ("admissions", sm.input.admissions_weights)]])
outs = [o for o in order if o in set(mix["outcome"])]
WO = list(sm.params.weight_outcomes)
fmt = FuncFormatter(lambda v, _: f"{v:g}")

# <figure name="exwas_mixtures">
n = len(outs)
fig = plt.figure(figsize=(15, 0.34 * n + 8.0))
gs = fig.add_gridspec(2, len(SETS), height_ratios=[0.34 * n + 1, 5.2], hspace=0.2, wspace=0.08, left=0.2,
                      right=0.985, top=0.9, bottom=0.05)
for j, st in enumerate(SETS):
    ax = fig.add_subplot(gs[0, j])
    for k, (s, (_, c)) in enumerate(SRC.items()):
        t = mix[(mix["set"] == st) & (mix["source"] == s)].set_index("outcome")
        for i, o in enumerate(outs):
            if o not in t.index:
                continue
            r = t.loc[o]
            y = i + (k - 0.5) * 0.32
            ax.plot([r["psi_lo"], r["psi_hi"]], [y, y], color=c, lw=0.9)
            ax.scatter(r["psi_rr"], y, s=16, color=c if r["p"] < 0.05 else "white", edgecolors=c, lw=0.9, zorder=3)
    ax.axvline(1, color=ps.REFERENCE, lw=0.8)
    nd = len(oc["definitions"])
    ax.axhspan(nd - 0.5, n - 0.5, color="#F3F3F3", zorder=0, lw=0)
    ax.set_xscale("log")
    ax.set_xlim(0.25, 4)
    ax.xaxis.set_major_formatter(fmt)
    ax.xaxis.set_minor_formatter(FuncFormatter(lambda v, _: ""))
    ax.set_xticks([0.25, 0.5, 1, 2, 4])
    ax.tick_params(labelsize=7)
    ax.set_ylim(n - 0.5, -0.5)
    ax.set_yticks(range(n))
    ax.set_yticklabels([textwrap.fill(labels[o], 40) for o in outs] if j == 0 else [], fontsize=7.5)
    ax.set_title(SET_TITLE.get(st, st), fontsize=9.5, loc="left", color=ps.TEXT)
    ax.set_xlabel("RR per quartile of the whole set (psi)", fontsize=7.5)
    ax.grid(axis="y", visible=False)
# weights of the socioeconomic set
gw = gs[1, :].subgridspec(1, 2, wspace=0.55)
for k, s in enumerate(SRC):
    ax = fig.add_subplot(gw[k])
    w = wts[(wts["set"] == "socioeconomic") & (wts["source"] == s) & wts["outcome"].isin(WO)]
    ex = w.groupby("label")["weight"].mean().sort_values().index.tolist()
    hh = 0.8 / len(WO)
    for j, o in enumerate(WO):
        t = w[w["outcome"] == o].set_index("label").reindex(ex)
        ax.barh(np.arange(len(ex)) + (j - (len(WO) - 1) / 2) * hh, t["weight"], height=hh * 0.9,
                color=["#BB0103", "#F4A261", "#1207A3", "#1982C4"][j], label=labels[o])
    ax.axvline(0, color=ps.TEXT, lw=0.7)
    ax.set_yticks(range(len(ex)))
    ax.set_yticklabels([lab + (" (reversed)" if bool(w[w["label"] == lab]["reversed"].iloc[0]) else "")
                        for lab in ex], fontsize=7.5)
    ax.set_xlim(-1, 1)
    ax.set_xticks([-1, -0.5, 0, 0.5, 1])
    ax.set_xlabel("qgcomp weight (positive: share of the positive sum; negative: of the negative sum)", fontsize=7.5)
    ax.set_title(f"Socioeconomic set weights, {SRC[s][0].split(' 2')[0].lower()}", fontsize=9.5, loc="left",
                 color=ps.TEXT)
    ax.legend(fontsize=7, frameon=False, loc="lower right")
    ax.grid(axis="y", visible=False)
H = fig.get_size_inches()[1]
fig.legend(handles=[Line2D([], [], marker="o", color=c, lw=0.9, label=lab) for lab, c in SRC.values()],
           loc="upper left", ncol=2, frameon=False, fontsize=8, bbox_to_anchor=(0.005, 1 - 0.62 / H))
fig.suptitle("Change ExWAS: mixtures (quantile g-computation)", x=0.01, y=1 - 0.08 / H, ha="left", fontsize=12.5,
             fontweight="bold", color=ps.TEXT)
fig.text(0.01, 1 - 0.40 / H, "Every member of a set in quartiles, all in one change model (adjuster + state, clustered "
         "CI); members oriented so that higher = more deprivation / less supply · filled = p < 0.05 · grey band: "
         "control outcomes (60+) · mean 2000-2010 exposome", fontsize=8, color=ps.TEXT2)
fig.savefig(sm.output[0], dpi=ps.DPI)
plt.close(fig)
# </figure>
print("written", file=sys.stderr)
