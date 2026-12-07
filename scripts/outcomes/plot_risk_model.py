"""Figures of the person-level risk model (scripts/outcomes/risk_model.py; Snakemake script).

- plots/<group>/risk_model_performance.png: what the municipality adds among people of the same age and sex
  (within-stratum AUC), share of the municipal deviance explained, and calibration by tenths of the predicted RR
  (cross-validated), per outcome.
- plots/<group>/risk_model_risks.png: lifetime and horizon risk by start age and sex, national rates and municipalities
  at the 5th / 50th / 95th percentile of the predicted risk.
- plots/<group>/risk_model_map.png: predicted lifetime risk at `map_age` per municipality (women and men), quintiles
  of each map (ColorBrewer Blues, cut points under the map).
"""
import os
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
for d in ("mortality", "geo", "exposome"):
    sys.path.insert(0, os.path.join(sm.scriptdir, "..", d))
import plot_style as ps  # noqa: E402
import mesh  # noqa: E402
import outline  # noqa: E402
import grid_classes as gc  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()
ocfg = sm.config["outcomes"]
pcfg = ocfg["prediction"]
OUT = list(pcfg["outcomes"])
lab = {o: ocfg["definitions"][o]["label"] for o in OUT}
FITP = "–".join(map(str, pcfg["fit_period"]))
perf = pd.read_csv(sm.input.performance, sep="\t")
cal = pd.read_csv(sm.input.calibration, sep="\t")
pct = pd.read_csv(sm.input.percentiles, sep="\t")
mun = pd.read_csv(sm.input.municipality, sep="\t", dtype={"mun": str})
MODELS = {"state": ("State", ps.PALETTE[3]), "exposome": ("Exposome", ps.PALETTE[0]),
          "exposome_state": ("Exposome + state", ps.PALETTE[6]),
          "exposome_interactions": ("Exposome × sex, age 80+", ps.PALETTE[2])}
SCHEMES = {"cv": f"{pcfg['folds']}-fold CV", "leave_one_state_out": "Leave one state out",
           "temporal": f"RR from {'–'.join(map(str, pcfg['train_period']))}"}
SEX = {1: ("Men", ps.PALETTE[0]), 2: ("Women", ps.PALETTE[1])}

# <figure name="risk_model_performance">
fig, axes = plt.subplots(3, len(OUT), figsize=(4.8 * len(OUT), 11.2), squeeze=False)
for j, o in enumerate(OUT):
    p = perf[perf["outcome"] == o]
    for row, (col, ylabel, ref) in enumerate([("auc_within", "AUC within sex × age strata", 0.5),
                                              ("deviance_explained", "Municipal deviance explained", 0.0)]):
        ax = axes[row, j]
        width = 0.8 / len(MODELS)
        for k, (m, (ml, colour)) in enumerate(MODELS.items()):
            v = [p[(p["model"] == m) & (p["scheme"] == s)][col].squeeze() if
                 len(p[(p["model"] == m) & (p["scheme"] == s)]) else np.nan for s in SCHEMES]
            v = [np.nan if not np.isscalar(x) else x for x in v]
            ax.bar(np.arange(len(SCHEMES)) + (k - (len(MODELS) - 1) / 2) * width, v, width=width, color=colour,
                   label=ml)
        ax.axhline(ref, color=ps.REFERENCE, lw=1)
        ax.set_xticks(range(len(SCHEMES)), list(SCHEMES.values()), fontsize=8)
        if row == 0:
            ax.set_ylim(0.45, max(0.75, perf["auc_within"].max() + 0.02))
            a0 = p[(p["model"] == "age_sex") & (p["scheme"] == "cv")]["auc"].squeeze()
            a1 = p[(p["model"] == pcfg["risk_model"]) & (p["scheme"] == "cv")]["auc"].squeeze()
            ps.title(ax, lab[o], f"AUC within sex × age (0.5 = age and sex only) · overall {a0:.3f} → {a1:.3f}")
        else:
            ps.title(ax, "", ylabel + " (vs national age-sex rates)")
        ax.grid(axis="x", visible=False)
        if j == 0 and row == 0:
            ax.legend(frameon=False, fontsize=8, loc="upper right")
    ax = axes[2, j]
    c = cal[cal["outcome"] == o]
    lim = [min(c["predicted_rr"].min(), c["observed_rr"].min()) * 0.9,
           max(c["predicted_rr"].max(), c["observed_rr"].max()) * 1.1]
    ax.plot(lim, lim, color=ps.REFERENCE, lw=1)
    ax.plot(c["predicted_rr"], c["observed_rr"], marker="o", color=ps.PALETTE[0], lw=1.5, ms=5)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ticks = [t for t in (0.2, 0.3, 0.5, 0.7, 1, 1.5, 2, 3) if lim[0] <= t <= lim[1]]
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_ticks(ticks, [f"{t:g}" for t in ticks])
        axis.set_ticks([], minor=True)
    ax.set_xlim(*lim)
    ax.set_ylim(*lim)
    ax.set_xlabel("Predicted RR (exposome model, cross-validated)")
    ax.set_ylabel("Observed / expected")
    s = perf[(perf["outcome"] == o) & (perf["model"] == pcfg["risk_model"]) & (perf["scheme"] == "cv")].iloc[0]
    ps.title(ax, "", f"Calibration by tenths of the predicted RR · slope {s['calibration_slope']:.2f}")
fig.suptitle(f"Risk model: death certified as the disease, from age, sex and the municipal exposome, {FITP}",
             x=0.01, ha="left", fontsize=13, fontweight="bold", color=ps.TEXT)
fig.tight_layout(rect=(0, 0, 1, 0.975))
fig.savefig(sm.output.performance, dpi=ps.DPI)
plt.close(fig)
# </figure>

# <figure name="risk_model_risks">
STY = {"P5": (":", "5th percentile"), "P50": ("-", "median municipality"), "P95": ("--", "95th percentile")}
fig, axes = plt.subplots(2, len(OUT), figsize=(4.8 * len(OUT), 8.4), squeeze=False)
for j, o in enumerate(OUT):
    for row, (col, text) in enumerate([("lifetime_risk_pct", "Lifetime risk (%)"),
                                       ("horizon_risk_pct", f"{pcfg['horizon']}-year risk (%)")]):
        ax = axes[row, j]
        for sex, (sl, colour) in SEX.items():
            t = pct[(pct["outcome"] == o) & (pct["sex"] == sex)]
            for pc, (ls, pl) in STY.items():
                u = t[t["percentile"] == pc].sort_values("start_age")
                ax.plot(u["start_age"], u[col], color=colour, ls=ls, lw=2 if pc == "P50" else 1.3, marker="o", ms=3,
                        label=f"{sl}, {pl}")
        ax.set_ylim(bottom=0)
        ax.set_xticks(sorted(pct["start_age"].unique()))
        ax.set_xlabel("Age now")
        ps.title(ax, lab[o] if row == 0 else "", text + " of dying with the disease as certified cause")
fig.suptitle(f"Predicted risk by age, sex and municipal exposome (period rates {FITP}, competing mortality included)",
             x=0.01, ha="left", fontsize=13, fontweight="bold", color=ps.TEXT)
handles, labels = axes[0, 0].get_legend_handles_labels()
fig.legend(handles, labels, frameon=False, fontsize=8.5, ncol=6, loc="upper left", bbox_to_anchor=(0.005, 0.955))
fig.tight_layout(rect=(0, 0, 1, 0.925))
fig.savefig(sm.output.risks, dpi=ps.DPI)
plt.close(fig)
# </figure>

# <figure name="risk_model_map">
codes, shapes, state_lines = mesh.load_mesh(sm.input.municipalities, sm.input.states)
BLUES = ["#eff3ff", "#bdd7e7", "#6baed6", "#3182bd", "#08519c"]
pw, ph, left, top, bottom = 4.2, 4.3, 0.55, 1.1, 0.9
fig = plt.figure(figsize=(left + pw * len(OUT) + 0.2, top + ph * 2 + bottom))
W, H = fig.get_size_inches()
border = None
for i, (sex, (sl, _)) in enumerate(sorted(SEX.items(), reverse=True)):
    y = bottom + (1 - i) * ph
    fig.text(0.25 / W, (y + ph / 2) / H, sl, rotation=90, ha="center", va="center", fontsize=12, fontweight="bold",
             color=ps.TEXT)
    for j, o in enumerate(OUT):
        ax = fig.add_axes([(left + j * pw) / W, (y + 0.45) / H, pw / W, (ph - 0.75) / H])
        v = mun[(mun["outcome"] == o) & (mun["sex"] == sex)].set_index("mun")["lifetime_risk_pct"]
        q = gc.cut_points([v], 5, False)
        cls = pd.Series(np.clip(np.searchsorted(q, v, side="left"), 1, 5) - 1, index=v.index)
        polys, colours = [], []
        for code, rs in zip(codes, shapes):
            c = cls.get(code, np.nan)
            polys += rs
            colours += [ps.HEATMAP_NA if pd.isna(c) else BLUES[int(c)]] * len(rs)
        border = outline.draw(ax, polys, colours, state_lines, border)
        ax.autoscale_view()
        ax.set_aspect(1 / np.cos(np.radians(15)))
        ax.axis("off")
        nat = pct[(pct["outcome"] == o) & (pct["sex"] == sex) & (pct["start_age"] == pcfg["map_age"])
                  & (pct["percentile"] == "national rates")]["lifetime_risk_pct"].iloc[0]
        ax.text(0, -0.02, "Cut points (%) " + " / ".join(f"{x:.2f}" for x in q[1:-1]) + f"\nNational rates {nat:.2f}%",
                transform=ax.transAxes, fontsize=7.5, color=ps.TEXT2, va="top", linespacing=1.4)
        if i == 0:
            ax.set_title(lab[o], fontsize=11, fontweight="bold", color=ps.TEXT, loc="left", pad=6)
handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in BLUES]
fig.legend(handles, ["Q1 (lowest 20%)", "Q2", "Q3", "Q4", "Q5 (highest 20%)"], loc="lower center",
           bbox_to_anchor=(0.5, 0.2 / H), ncol=5, frameon=False, fontsize=9.5,
           title="Quintile of the municipalities (own cut points per map)", title_fontsize=9.5)
fig.text(0.012, 1 - 0.2 / H, f"Predicted lifetime risk at age {pcfg['map_age']} of dying with the disease as certified "
         f"cause, from the municipal exposome", fontsize=14, fontweight="bold", color=ps.TEXT, va="top")
fig.text(0.012, 1 - 0.55 / H, f"Exposome model (no state effects), period rates {FITP}, competing mortality from the "
         "all-cause exposome model · reflects certification as much as disease", fontsize=8.5, color=ps.TEXT2, va="top")
fig.savefig(sm.output.map, dpi=ps.DPI)
plt.close(fig)
# </figure>
print("figures written", file=sys.stderr)
