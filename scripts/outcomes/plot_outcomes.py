"""SMR maps of the outcomes (Snakemake script; tables from scripts/outcomes/observed_expected.py).

- one figure per entry of config `outcomes.smr_maps` (file stem -> outcomes, e.g. outcome_smr_map.png): municipal SMR (observed / expected from national sex x age rates of the period) of each
  outcome (columns) in each period of config `outcomes.map_periods` (rows), empirical-Bayes smoothed towards the
  national level (Poisson-gamma, global prior), drawn as quintile classes computed separately for each outcome x period
  (ColorBrewer Blues; cut points under each map; scripts/exposome/grid_classes.py); each panel gives the deaths and the
  SMR of each region (raw: observed / expected summed over the region). The classes are also written to
  results/neurodegenerative_diseases/outcome_smr_quintiles.tsv (period, outcome, mun, smr_eb, quintile).
Rare outcomes: when the empirical-Bayes prior variance is ~0 every municipality is shrunk to the national level and the
quintile cut points tie; the panel is then drawn grey with a note (quintile empty in the table).
Source (params.source, scripts/outcomes/source.py): deaths (SMR), or SUS admissions (SAR, standardised admission ratio;
files admissions_smr_map*.png, periods of config `admissions.map_periods`); the code blocks are named after the death
figures and shared by the admission figures.
"""
import os
import sys
import textwrap

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "mortality"))
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "geo"))
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "exposome"))
import plot_style as ps  # noqa: E402
import mesh  # noqa: E402
import outline  # noqa: E402
import grid_classes as gc  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
sys.path.insert(0, sm.scriptdir)
import source as osrc  # noqa: E402

ps.apply()
ocfg = osrc.load(sm)
T = ocfg["text"]
ecfg = ocfg["exwas"]
defs = ocfg["definitions"]
oe = osrc.read(sm.input.observed_expected, ocfg, dtype={"mun": str})
summ = osrc.read(sm.input.summary, ocfg).set_index(["period", "outcome"])
regions = pd.read_csv(sm.input.regions, sep="\t", dtype={"uf": str}).set_index("uf")["region"]

codes, shapes, state_lines = mesh.load_mesh(sm.input.municipalities, sm.input.states)
border = None
periods = [f"{a}-{b}" for a, b in ocfg["map_periods"]]
quint_rows = []
K = 5
CLASS_COLOURS = ["#eff3ff", "#bdd7e7", "#6baed6", "#3182bd", "#08519c"]   # ColorBrewer Blues, 5 steps
ABBR = {"North": "N", "Northeast": "NE", "Center-West": "CW", "Southeast": "SE", "South": "S"}
figures = ocfg["smr_maps"]
outputs = {os.path.basename(f)[:-4]: f for f in sm.output.maps}
outputs = {k: outputs[osrc.stem(k, ocfg)] for k in figures}   # death stem -> output of this source


def smr_figure(names, path):
    """One SMR map figure: rows = periods, columns = outcomes."""
    global border
    pw, ph, left, top, bottom = 4.2, 4.5, 0.55, 2.3, 1.0
    fig = plt.figure(figsize=(left + pw * len(names) + 0.2, top + ph * len(periods) + bottom))
    W, H = fig.get_size_inches()
    for i, per in enumerate(periods):
        y = bottom + (len(periods) - 1 - i) * ph
        fig.text(0.25 / W, (y + ph / 2) / H, per, rotation=90, ha="center", va="center", fontsize=12, fontweight="bold",
                 color=ps.TEXT)
        for j, name in enumerate(names):
            ax = fig.add_axes([(left + j * pw) / W, (y + 0.55) / H, pw / W, (ph - 0.75) / H])
            t = oe[(oe["outcome"] == name) & (oe["period"] == per)].set_index("mun")
            try:
                q = gc.cut_points([t["smr_eb"]], K, False)
                cls = np.clip(np.searchsorted(q, t["smr_eb"], side="left"), 1, K) - 1   # (q[i], q[i+1]] -> class i
                cls = pd.Series(cls, index=t.index)
            except ValueError:   # tied cut points: no between-municipality variation left after smoothing
                q, cls = None, pd.Series(np.nan, index=t.index)
            polys, colours = [], []
            for code, rs in zip(codes, shapes):
                c = cls.get(code, np.nan)
                polys += rs
                colours += [ps.HEATMAP_NA if pd.isna(c) else CLASS_COLOURS[int(c)]] * len(rs)
            border = outline.draw(ax, polys, colours, state_lines, border)
            ax.autoscale_view()
            ax.set_aspect(1 / np.cos(np.radians(15)))
            ax.axis("off")
            quint_rows.append(pd.DataFrame({"period": per, "outcome": name, "mun": cls.index, "smr_eb": t["smr_eb"].values,
                                            "quintile": cls.values + 1}))
            if q is None:
                ax.text(0.5, 0.5, "No between-municipality variation\nafter smoothing (too few " + T["unit"] + ")",
                        transform=ax.transAxes, ha="center", va="center", fontsize=9, color=ps.TEXT)
            s = summ.loc[(per, name)]
            reg = t.assign(region=t.index.str[:2].map(regions)).groupby("region")[["observed", "expected"]].sum()
            reg = (reg["observed"] / reg["expected"]).reindex(list(ABBR))
            note = f"{int(s.deaths_used):,} {T['unit']}"
            if defs[name].get("source") == "any_mention":
                note += f" ({s.underlying_pct:.0f}% as {T['main']})"
            ax.text(0.0, -0.02, note + ("\nCut points " + " / ".join(gc.number(v) for v in q[1:-1]) if q is not None else "\nNo classes")
                    + f"\n{T['ratio']} " + " · ".join(f"{ABBR[r]} {v:.2f}" for r, v in reg.items()),
                    transform=ax.transAxes, fontsize=7.5, color=ps.TEXT2, va="top", linespacing=1.4)
            if i == 0:
                src = defs[name].get("source", "underlying")
                sub = (f"{T['mention']}: {', '.join(defs[name]['any'])}; {T['unit']} with "
                       f"{', '.join(defs[name]['exclude_any'])} left out" if src == "any_mention"
                       else f"{T['main']} {', '.join(defs[name]['codes'])}")
                ax.set_title(textwrap.fill(defs[name]["label"], 34), fontsize=11, fontweight="bold", color=ps.TEXT,
                             loc="left", pad=30)
                ax.text(0, 1.0, textwrap.fill(sub, 60), transform=ax.transAxes, fontsize=7.5, color=ps.TEXT2,
                        va="bottom", linespacing=1.3)
            print(f"{per} {name}: EB {T['ratio']} P5 {t['smr_eb'].quantile(.05):.2f}, P95 {t['smr_eb'].quantile(.95):.2f}; median "
                  f"EB weight {t['eb_weight'].median():.2f}", file=sys.stderr)
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in CLASS_COLOURS]
    fig.legend(handles, [f"Q{i + 1}" + (" (lowest 20%)" if i == 0 else " (highest 20%)" if i == K - 1 else "")
                         for i in range(K)],
               loc="lower center", bbox_to_anchor=(0.5, 0.25 / H), ncol=K, frameon=False, fontsize=9.5,
               title=f"Quintile of the empirical-Bayes {T['ratio']} within each outcome and period (cut points under "
                     f"each map)",
               title_fontsize=9.5)
    noun = T["noun"] if ocfg["source"] == "deaths" else "SUS hospital admissions"
    fig.text(0.012, 1 - 0.2 / H, (f"Non-degenerative neurological comparators: {noun} above or below the "
                                  f"age-expected level, by period") if "comparators" in path else
             (f"Neurodegenerative mortality above or below the age-expected level, by period" if ocfg["source"] ==
              "deaths" else f"Neurological {noun} above or below the age- and sex-expected level, by period"),
             fontsize=14, fontweight="bold", color=ps.TEXT, va="top")
    if ocfg["source"] == "deaths":
        caption = ("SIM deaths by municipality of residence. Expected deaths from the national rates by sex and 5-year "
                   "age group (80+ open) of EACH period, so every row is relative to its own national level "
                   "(registration of dementia grew a lot: classes do not show change over time). Classes = quintiles "
                   "of the SMR shrunk towards 1 by Poisson-gamma empirical Bayes (small municipalities move most), "
                   "computed separately for each map, so every map has 20% of the municipalities in each class. Region "
                   "values: observed / expected deaths summed over the region (not smoothed). First period starts in "
                   "2000 (municipal population estimates start in 2000).")
    else:
        caption = ("SIH/SUS type 1 admissions (competence year) by municipality of residence, main diagnosis (any "
                   "mention: main or secondary diagnosis). SAR = standardised admission ratio: observed / expected "
                   "admissions, expected from the national rates by sex and 5-year age group (80+ open) of EACH period, "
                   "so every row is relative to its own national level. Only SUS-financed admissions: the ratio mixes "
                   "disease frequency, access to hospitals and dependence on SUS (lower where private health plans are "
                   "common). Classes = quintiles of the SAR shrunk towards 1 by Poisson-gamma empirical Bayes, computed "
                   "separately for each map. Region values: observed / expected admissions summed over the region (not "
                   "smoothed). Periods stop before COVID-19 (SIH reduced files start in 2008).")
    fig.text(0.012, 1 - 0.55 / H, textwrap.fill(caption, int(W * 15)), fontsize=8.5, color=ps.TEXT2, va="top",
             linespacing=1.4)
    fig.savefig(path, dpi=ps.DPI)
    plt.close(fig)


# <figure name="outcome_smr_map">
smr_figure(figures["outcome_smr_map"], outputs["outcome_smr_map"])
# </figure>

# <figure name="outcome_smr_map_more">
smr_figure(figures["outcome_smr_map_more"], outputs["outcome_smr_map_more"])
# </figure>

# <figure name="outcome_smr_map_comparators">
smr_figure(figures["outcome_smr_map_comparators"], outputs["outcome_smr_map_comparators"])
# </figure>

for stem in set(figures) - {"outcome_smr_map", "outcome_smr_map_more", "outcome_smr_map_comparators"}:
    smr_figure(figures[stem], outputs[stem])
pd.concat(quint_rows).to_csv(sm.output.quintiles, sep="\t", index=False, float_format="%.6g")
