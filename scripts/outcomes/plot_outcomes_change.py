"""Heatmap of the change ExWAS (Snakemake script; table from scripts/outcomes/exwas_outcomes_change.py).

plots/neurodegenerative_diseases/exwas_outcomes_change.png (change between the two periods of config
`outcomes.change.periods`; the annual-trend figure was removed, user decision 2026-12-06): rows = the mapped exposures grouped by map set, columns =
outcome x exposome year (x initial-level adjustment, config `outcomes.change.baseline`); colour = log RR per SD (diverging, symmetric around
1, one scale per figure), text = RR; * = q < alpha and RR beyond the mark threshold (bold); grey = not available.
Other outcome sources pass `params.settings` (labels = outcome -> label, periods, noun, ratio, cases,
adjuster, note); defaults = the SIM mortality wording and config `outcomes`.
"""
import os
import sys
import textwrap

import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "mortality"))
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "exposome"))
import plot_style as ps  # noqa: E402
from map_variables import map_variables  # noqa: E402
sys.path.insert(0, sm.scriptdir)
import source as osrc  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()
ocfg = osrc.load(sm)   # deaths or SUS admissions (params.source); births pass params.settings
T = ocfg["text"]
ecfg, ccfg = ocfg["exwas"], ocfg["change"]
settings = getattr(sm.params, "settings", None) or {}
labels = settings.get("labels", {k: v["label"] for k, v in ocfg["definitions"].items()})
DIV = LinearSegmentedColormap.from_list("div", ps.HEATMAP)
res = pd.read_csv(sm.input.table, sep="\t")
mapped, group_of, short = map_variables(sm.config)
names = list(labels)
# columns grouped by outcome category (config `outcomes.categories`, user request 2026-12-06) when every outcome has one
cat_of = {k: v.get("category") for k, v in ocfg["definitions"].items()}
CATS = list(ocfg.get("categories", {}))
CAT_TITLE = {"neurodegenerative": "Neurodegenerative", "mixed": "Mixed causes",
             "non_degenerative": "Non-degenerative comparators"}
grouped = bool(CATS) and all(cat_of.get(n) in CATS for n in names)
if grouped:
    names = sorted(names, key=lambda n: CATS.index(cat_of[n]))
years = [str(y) for y in ecfg["exposome_years"]]
MEANS = ecfg.get("exposome_means", {})
EXPO = "; ".join(f"exposome {y} = mean of the {' and '.join(map(str, MEANS[y]))} censuses (one year when the other has "
                 f"no value)" for y in years if y in MEANS)
(p1a, p1b), (p2a, p2b) = settings.get("periods", ccfg["periods"])
NOUN, RATIO, CASES = (settings.get(k, d) for k, d in (("noun", T["noun"]), ("ratio", T["ratio"]),
                                                      ("cases", T["unit"])))
STD = settings.get("standard", "sex x age rates")
ADJ = settings.get("adjuster", "% ill-defined causes" if ocfg["source"] == "deaths" else T["adjuster_short"])
NOTE = settings.get("note", "Change mostly reflects convergence: municipalities that started low rose most, largely "
                            "registration catching up." if ocfg["source"] == "deaths" else
                    "SAR = standardised admission ratio. SIH counts only SUS-financed admissions: associations mix "
                    "disease, access to hospitals and dependence on SUS.")
RESTRICT = getattr(sm.params, "restrict", None)   # registration-quality restriction (exwas_outcomes_change_restricted)
if RESTRICT is not None:
    NOTE = (f"Only municipalities with < {RESTRICT}% of all deaths from ill-defined causes (R00-R99) in {p1a}-{p1b} "
            f"(good death registration from the start). " + NOTE)
TEXT = {
    "change": (f"Exposome of earlier census years and the CHANGE of {NOUN} between two periods"
               + (f" (municipalities with < {RESTRICT}% ill-defined deaths)" if RESTRICT is not None else ""),
               f"Ratio of {RATIO} {p2a}-{p2b} / {RATIO} {p1a}-{p1b} per 1 SD of the exposure (binomial model of the "
               f"{CASES} of the final period out of both, offset log(E final / E initial); each period's expected "
               f"{CASES} from its own national {STD}, so the change is relative to Brazil; adjusted for the change in "
               f"{ADJ} and state; cluster-robust SE by state)."),
}


def heatmap(approach, path):
    r = res[res["approach"] == approach]
    bases = list(ccfg.get("baseline", ["no", "yes"]))
    nb = len(bases)
    cols = [(o, y, b) for o in names for y in years for b in bases]
    order = [v for v in mapped if v in set(r["exposure"])]
    R = r.pivot_table(index="exposure", columns=["outcome", "exposome_year", "baseline"], values="rr").reindex(
        index=order, columns=pd.MultiIndex.from_tuples(cols))
    M = r.assign(m=r["marked"].astype(int)).pivot_table(index="exposure", columns=["outcome", "exposome_year",
        "baseline"], values="m", aggfunc="max").reindex(index=order, columns=pd.MultiIndex.from_tuples(cols)).fillna(
        0).astype(bool)
    L = np.log(R.to_numpy())
    lim = np.nanmax(np.abs(L))
    norm = TwoSlopeNorm(vcenter=0, vmin=-lim, vmax=lim)
    n, m = len(order), len(cols)
    per = len(years) * nb
    cell, cw = 0.3, (0.55 if nb > 1 else 0.7) if per > 1 else 1.05   # one column per outcome: wider cells
    wrap = (18 if nb == 1 and len(years) == 2 else 22) if per > 1 else 14
    nlines = max(len(textwrap.wrap(labels[o], wrap)) for o in names)
    lab_y = -2.2 if per > 1 else -0.7                       # bottom of the outcome labels (cell units)
    cat_y = min(-3.95, lab_y - 0.48 * nlines - 0.35)          # category bracket above the labels
    left, bottom = 3.4, 0.4
    top = max(2.75 if grouped else 2.3, 1.6 + (-cat_y + 0.6) * cell if grouped else 1.6 + (-lab_y + 0.48 * nlines) *
              cell)
    fig = plt.figure(figsize=(left + m * cw + 0.3, top + n * cell + bottom))
    W, H = fig.get_size_inches()
    ax = fig.add_axes([left / W, bottom / H, m * cw / W, n * cell / H])
    img = DIV(norm(np.nan_to_num(L)))
    img[np.isnan(L)] = (0.85, 0.85, 0.85, 1)
    ax.imshow(img, aspect="auto", interpolation="nearest")
    for i in range(n):
        for j in range(m):
            if not np.isnan(L[i, j]):
                ax.text(j, i, f"{R.iat[i, j]:.2f}" + ("*" if M.iat[i, j] else ""), ha="center", va="center",
                        fontsize=6.3, color="white" if abs(L[i, j]) > 0.6 * lim else ps.TEXT,
                        fontweight="bold" if M.iat[i, j] else "normal")
    for j in range(per, m, per):
        new_cat = grouped and cat_of[names[j // per]] != cat_of[names[j // per - 1]]
        ax.axvline(j - 0.5, color="white", lw=9 if new_cat else 3)
    for j in range(nb, m, nb):
        if j % per:
            ax.axvline(j - 0.5, color="white", lw=1.2)
    ax.set_yticks(range(n), [short[v] for v in order], fontsize=8)
    if nb > 1:
        ax.set_xticks(range(m), ["–" if b == "no" else "+ level" for _, _, b in cols], fontsize=6.5)
    else:
        ax.set_xticks([])
    ax.xaxis.tick_top()
    ax.tick_params(length=0)
    ax.grid(False)
    for sp in ax.spines.values():
        sp.set_visible(False)
    for k in range(0, m, nb) if len(years) > 1 else []:   # one exposome column per outcome: no year row
        ax.text(k + (nb - 1) / 2, -1.25 if nb > 1 else -0.7, str(cols[k][1]), ha="center", va="bottom",
                fontsize=7.5, color=ps.TEXT2)
    for b, o in enumerate(names):
        ax.text(b * per + (per - 1) / 2, lab_y, textwrap.fill(labels[o], wrap), ha="center", va="bottom",
                fontsize=8, fontweight="bold", color=ps.TEXT, linespacing=1.2)
    if grouped:
        for c in dict.fromkeys(cat_of[o] for o in names):
            idx = [b for b, o in enumerate(names) if cat_of[o] == c]
            a0, a1 = idx[0] * per - 0.35, (idx[-1] + 1) * per - 0.65
            ax.plot([a0, a1], [cat_y, cat_y], color=ps.TEXT2, lw=0.9, clip_on=False)
            ax.text((a0 + a1) / 2, cat_y - 0.15, CAT_TITLE.get(c, c), ha="center", va="bottom", fontsize=9.5,
                    fontweight="bold", color=ps.TEXT)
    trans = ax.get_yaxis_transform()
    start = 0
    for dname in dict.fromkeys(group_of[v] for v in order):
        k = sum(group_of[v] == dname for v in order)
        end = start + k - 1
        x = -2.6 / (m * cw)
        ax.plot([x, x], [start - 0.4, end + 0.4], transform=trans, color=ps.TEXT2, lw=0.7, clip_on=False)
        ax.text(x - 0.05 / (m * cw), (start + end) / 2, textwrap.fill(dname, max(8, int(k * cell / 0.07)),
                break_long_words=False), transform=trans, rotation=90, ha="right", va="center", ma="center",
                fontsize=8, color=ps.TEXT, fontweight="bold")
        if start > 0:
            ax.axhline(start - 0.5, color="white", lw=1.4)
        start = end + 1
    ax.set_xlim(-0.5, m - 0.5)       # the bracket lines must not widen the data limits
    ax.set_ylim(n - 0.5, -0.5)
    title, sub = TEXT[approach]
    fig.text(0.012, 1 - 0.15 / H, title, fontsize=12.5, fontweight="bold", color=ps.TEXT, va="top")
    fig.text(0.012, 1 - 0.45 / H, textwrap.fill(
        sub + (f" Columns: exposome {', '.join(years)}; '–' without and '+ level' with the initial level (log empirical-Bayes "
               f"{RATIO} {p1a}-{p1b}) as adjuster." if nb > 1 else
               (" Columns: exposome census year;" if len(years) > 1 else f" {EXPO.capitalize()};")
               + " not adjusted for the initial level.")
        + (" Outcomes grouped by category: neurodegenerative, mixed causes (degenerative and vascular / unknown together), non-degenerative comparators." if grouped else "")
        + f" * = Benjamini-Hochberg q < {ecfg['alpha']} and RR >= {ecfg['mark_min_rr']} or <= 1/{ecfg['mark_min_rr']}. "
        + NOTE,
        int(W * 17)), fontsize=7.2, color=ps.TEXT2, va="top", linespacing=1.35)
    fig.savefig(path, dpi=ps.DPI)
    plt.close(fig)
    print(f"{approach}: {n} exposures x {m} columns; |log RR| max {lim:.2f}", file=sys.stderr)


# <figure name="exwas_outcomes_change">
heatmap("change", sm.output.change)
# </figure>
