"""Concordance of the change ExWAS between SIM deaths and SIH admissions (Snakemake script).

User request 2026-12-06 ("concordância"): deaths and SUS admissions are independent registration systems, so an
exposure whose change RR agrees between them is less likely to be an artefact of one system. For every version (all
municipalities, and each registration-quality restriction) and every outcome present in both tables, the exposures
(same mean 2000-2010 exposome) are paired and classified:
- both marked, same direction (replicated); both marked, opposite directions;
- marked in one source only (with the direction of the other: same / opposite);
- neither marked.
Marked = q < alpha and RR beyond the threshold, as in each ExWAS.

Inputs: input.deaths / input.admissions (lists in the same order as params.versions). Outputs:
results/neurodegenerative_diseases/exwas_source_concordance.tsv (version x outcome: exposures, Pearson correlation
of the log RR with its two-sided p value (p_corr) and the Benjamini-Hochberg adjusted p over the outcomes of the
version (q_corr; user request 2026-12-07: written next to r in the panels; the exposures are correlated with each
other, so these p values are optimistic), % same sign, counts per class, replicated exposures with both RRs),
exwas_source_concordance_pairs.tsv (version, outcome, exposure, rr / q / marked of both sources, class) and one
scatter figure per version (deaths RR vs admissions RR, log scales, one panel per outcome).
"""
import sys
import textwrap
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
from scipy.stats import pearsonr
from statsmodels.stats.multitest import multipletests

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, str(Path(sm.input.style).parent))
import plot_style as ps  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()
defs = sm.config["outcomes"]["definitions"]
labels = {k: v["label"] for k, v in defs.items()}
versions = list(sm.params.versions)
KEYS = ["outcome", "exposome_year", "exposure"]
CLASS = {"replicated": ("Marked in both, same direction", "#BB0103"),
         "opposite": ("Marked in both, opposite", "#1207A3"),
         "one_same": ("Marked in one, same direction in the other", "#F4A261"),
         "one_opposite": ("Marked in one, opposite in the other", "#7FB3D5"),
         "none": ("Marked in neither", "#BDBDBD")}


def classify(r):
    same = np.sign(np.log(r["rr_deaths"])) == np.sign(np.log(r["rr_admissions"]))
    if r["marked_deaths"] and r["marked_admissions"]:
        return "replicated" if same else "opposite"
    if r["marked_deaths"] or r["marked_admissions"]:
        return "one_same" if same else "one_opposite"
    return "none"


pairs, summary = [], []
for version, fd, fa in zip(versions, sm.input.deaths, sm.input.admissions):
    d = pd.read_csv(fd, sep="\t")
    a = pd.read_csv(fa, sep="\t")
    d, a = d[~d["baseline"].astype(bool)], a[~a["baseline"].astype(bool)]
    m = d[KEYS + ["label", "rr", "q_bh", "marked", "n"]].merge(
        a[KEYS + ["rr", "q_bh", "marked", "n"]], on=KEYS, suffixes=("_deaths", "_admissions"))
    m = m.dropna(subset=["rr_deaths", "rr_admissions"])
    m["class"] = m.apply(classify, axis=1)
    m["version"] = version
    pairs.append(m)
    for o in [o for o in defs if o in set(m["outcome"])]:
        t = m[m["outcome"] == o]
        ld, la = np.log(t["rr_deaths"]), np.log(t["rr_admissions"])
        rep = t[t["class"] == "replicated"].sort_values("rr_deaths")
        row = dict(version=version, outcome=o, label=labels[o], exposures=len(t),
                   municipalities_deaths=int(t["n_deaths"].median()),
                   municipalities_admissions=int(t["n_admissions"].median()),
                   corr_log_rr=np.corrcoef(ld, la)[0, 1],
                   p_corr=pearsonr(ld, la).pvalue if len(t) > 2 else np.nan, same_sign_pct=100 * (np.sign(ld) == np.sign(la)).mean(),
                   marked_deaths=int(t["marked_deaths"].sum()), marked_admissions=int(t["marked_admissions"].sum()),
                   **{k: int((t["class"] == k).sum()) for k in CLASS},
                   replicated_exposures="; ".join(f"{r.exposure} {r.rr_deaths:.2f}/{r.rr_admissions:.2f}"
                                                  for r in rep.itertuples()))
        summary.append(row)
        print(f"{version} / {o}: r = {row['corr_log_rr']:.2f}, same sign {row['same_sign_pct']:.0f}%, marked "
              f"{row['marked_deaths']} deaths / {row['marked_admissions']} admissions, replicated "
              f"{row['replicated']}, opposite {row['opposite']}: {row['replicated_exposures']}", file=sys.stderr)

S = pd.DataFrame(summary)
S.insert(S.columns.get_loc("p_corr") + 1, "q_corr", np.nan)
for _, g in S.groupby("version"):   # adjusted over the outcomes (panels) of one figure
    ok = g["p_corr"].notna()
    S.loc[g.index[ok], "q_corr"] = multipletests(g.loc[ok, "p_corr"], method="fdr_bh")[1]


def p_text(q):
    """Adjusted p for a panel title."""
    return "–" if not np.isfinite(q) else "< 0.001" if q < 0.001 else f"= {q:.3f}" if q < 0.1 else f"= {q:.2f}"

S.to_csv(sm.output.summary, sep="\t", index=False, float_format="%.4g")
P = pd.concat(pairs)
P[["version"] + KEYS + ["label", "rr_deaths", "q_bh_deaths", "marked_deaths", "rr_admissions", "q_bh_admissions",
                         "marked_admissions", "class"]].to_csv(sm.output.pairs, sep="\t", index=False,
                                                                float_format="%.5g")

fmt = FuncFormatter(lambda v, _: f"{v:g}")
for version, path in zip(versions, sm.output.figures):
    # <figure name="exwas_source_concordance">
    m = P[P["version"] == version]
    outs = [o for o in defs if o in set(m["outcome"])]
    NC = 4
    NR = -(-len(outs) // NC)
    fig, axes = plt.subplots(NR, NC, figsize=(3.5 * NC, 3.7 * NR + 1.4), squeeze=False)
    for ax in axes.flat[len(outs):]:
        ax.set_visible(False)
    for ax, o in zip(axes.flat, outs):
        t = m[m["outcome"] == o]
        lo = min(t["rr_deaths"].min(), t["rr_admissions"].min()) * 0.95
        hi = max(t["rr_deaths"].max(), t["rr_admissions"].max()) * 1.05
        ax.plot([lo, hi], [lo, hi], color=ps.REFERENCE, lw=0.8, zorder=1)
        ax.axhline(1, color=ps.GRID, lw=0.8, zorder=0)
        ax.axvline(1, color=ps.GRID, lw=0.8, zorder=0)
        for k, (_, colour) in reversed(list(CLASS.items())):
            u = t[t["class"] == k]
            ax.scatter(u["rr_deaths"], u["rr_admissions"], s=22 if k != "none" else 12, color=colour,
                       zorder=3 if k != "none" else 2, linewidths=0)
        for r in t[t["class"].isin(["replicated", "opposite"])].itertuples():
            ax.annotate(r.label, (r.rr_deaths, r.rr_admissions), fontsize=6, color=ps.TEXT2, xytext=(3, 2),
                        textcoords="offset points")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
        for axis in (ax.xaxis, ax.yaxis):
            axis.set_major_formatter(fmt)
            axis.set_minor_formatter(fmt)
        ax.tick_params(labelsize=6.5, length=0, which="both")
        r = S[(S["version"] == version) & (S["outcome"] == o)].iloc[0]
        ax.set_title(f"{textwrap.fill(labels[o], 34)}\nr = {r['corr_log_rr']:.2f} (adjusted p {p_text(r['q_corr'])})\nreplicated {r['replicated']}"
                     f" · opposite {r['opposite']}", fontsize=8.5, color=ps.TEXT, loc="left")
        ax.grid(False)
    for ax in axes[-1]:
        ax.set_xlabel("RR per SD, deaths", fontsize=8)
    for ax in axes[:, 0]:
        ax.set_ylabel("RR per SD, SUS admissions", fontsize=8)
    handles = [Line2D([], [], marker="o", color=c, linestyle="", markersize=5, label=lab) for lab, c in CLASS.values()]
    H = fig.get_size_inches()[1]
    fig.legend(handles=handles, loc="upper left", ncol=5, frameon=False, fontsize=8, bbox_to_anchor=(0.005, 1 - 0.70 / H))
    sub = ("all municipalities" if version == "all" else
           f"municipalities with < {version.split('_')[-1]}% ill-defined deaths in the initial period")
    fig.suptitle(f"Change ExWAS: deaths (SIM) vs SUS admissions (SIH), {sub}", x=0.01, y=1 - 0.08 / H, ha="left",
                 fontsize=12.5, fontweight="bold", color=ps.TEXT)
    fig.text(0.01, 1 - 0.32 / H, "Each point = one exposure of the 2000-2010 mean exposome · diagonal = same RR · "
             "deaths 2000-2010 -> 2015-2019, admissions 2008-2010 -> 2015-2019 · labelled: marked in both sources\n"
             "r = Pearson correlation of the log RR; adjusted p = Benjamini-Hochberg over the panels",
             fontsize=8.5, color=ps.TEXT2, va="top", linespacing=1.4)
    fig.tight_layout(rect=(0, 0, 1, 1 - 1.05 / H))
    fig.savefig(path, dpi=ps.DPI)
    plt.close(fig)
    # </figure>
print("written", file=sys.stderr)
