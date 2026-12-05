"""Figures of the outcome analyses (Snakemake script; tables from scripts/outcomes/observed_expected.py and
exwas_outcomes.py).

- plots/outcome_smr_map.png: municipal SMR (observed / expected from national sex x age rates of the period) of each
  outcome (columns) in each period of config `outcomes.map_periods` (rows), empirical-Bayes smoothed towards the
  national level (Poisson-gamma, global prior), diverging log scale centred on 1 (plot_style.HEATMAP; ends 0.5 and 2,
  beyond them the end colour); each panel gives the deaths and the SMR of each region (raw: observed / expected summed
  over the region).
- plots/exwas_outcomes.png: ExWAS heatmap, rows = the mapped exposures grouped by map set (as in the map figures), columns = outcome x
  exposome year; colour = log RR per SD (diverging, symmetric around RR 1), text = RR; * = q < alpha and RR beyond the
  mark threshold; grey = not in that census year or not converged.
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
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "geo"))
sys.path.insert(0, os.path.join(sm.scriptdir, "..", "exposome"))
import plot_style as ps  # noqa: E402
import mesh  # noqa: E402
import outline  # noqa: E402
from map_variables import map_variables  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()
ocfg = sm.config["outcomes"]
ecfg = ocfg["exwas"]
defs = ocfg["definitions"]
DIV = LinearSegmentedColormap.from_list("div", ps.HEATMAP)
oe = pd.read_csv(sm.input.observed_expected, sep="\t", dtype={"mun": str})
summ = pd.read_csv(sm.input.summary, sep="\t").set_index(["period", "outcome"])
ex = pd.read_csv(sm.input.exwas, sep="\t")
mapped, group_of, short = map_variables(sm.config)
regions = pd.read_csv(sm.input.regions, sep="\t", dtype={"uf": str}).set_index("uf")["region"]

# <figure name="outcome_smr_map">
codes, shapes, state_lines = mesh.load_mesh(sm.input.municipalities, sm.input.states)
border = None
norm = TwoSlopeNorm(vcenter=0, vmin=np.log(0.5), vmax=np.log(2))
names = list(defs)
periods = [f"{a}-{b}" for a, b in ocfg["map_periods"]]
ABBR = {"North": "N", "Northeast": "NE", "Center-West": "CW", "Southeast": "SE", "South": "S"}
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
        polys, colours = [], []
        for code, rs in zip(codes, shapes):
            x = t["smr_eb"].get(code, np.nan)
            polys += rs
            colours += [ps.HEATMAP_NA if pd.isna(x) else DIV(norm(np.clip(np.log(x), np.log(0.5), np.log(2))))] * len(rs)
        border = outline.draw(ax, polys, colours, state_lines, border)
        ax.autoscale_view()
        ax.set_aspect(1 / np.cos(np.radians(15)))
        ax.axis("off")
        s = summ.loc[(per, name)]
        reg = t.assign(region=t.index.str[:2].map(regions)).groupby("region")[["observed", "expected"]].sum()
        reg = (reg["observed"] / reg["expected"]).reindex(list(ABBR))
        note = f"{int(s.deaths_used):,} deaths"
        if defs[name].get("source") == "any_mention":
            note += f" ({s.underlying_pct:.0f}% as underlying cause)"
        ax.text(0.0, -0.02, note + "\nSMR " + " · ".join(f"{ABBR[r]} {v:.2f}" for r, v in reg.items()),
                transform=ax.transAxes, fontsize=7.5, color=ps.TEXT2, va="top", linespacing=1.4)
        if i == 0:
            src = defs[name].get("source", "underlying")
            sub = (f"any line of the certificate: {', '.join(defs[name]['any'])}; deaths with "
                   f"{', '.join(defs[name]['exclude_any'])} left out" if src == "any_mention"
                   else f"underlying cause {', '.join(defs[name]['codes'])}")
            ax.set_title(textwrap.fill(defs[name]["label"], 34), fontsize=11, fontweight="bold", color=ps.TEXT,
                         loc="left", pad=30)
            ax.text(0, 1.0, textwrap.fill(sub, 60), transform=ax.transAxes, fontsize=7.5, color=ps.TEXT2,
                    va="bottom", linespacing=1.3)
        print(f"{per} {name}: EB SMR P5 {t['smr_eb'].quantile(.05):.2f}, P95 {t['smr_eb'].quantile(.95):.2f}; median "
              f"EB weight {t['eb_weight'].median():.2f}", file=sys.stderr)
cax = fig.add_axes([(left + pw * 0.6) / W, 0.45 / H, (pw * (len(names) - 1.2)) / W, 0.15 / H])
cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=DIV), cax=cax, orientation="horizontal")
ticks = [0.5, 0.67, 0.8, 1, 1.25, 1.5, 2]
cb.set_ticks(np.log(ticks), labels=["≤ 0.5", "0.67", "0.8", "1", "1.25", "1.5", "≥ 2"])
cb.ax.tick_params(labelsize=8.5, colors=ps.TEXT2, length=0)
cb.outline.set_visible(False)
cb.set_label("Standardised mortality ratio (1 = national level of the period for the same age and sex), empirical Bayes",
             fontsize=9, color=ps.TEXT2)
fig.text(0.012, 1 - 0.2 / H, "Neurodegenerative mortality above or below the age-expected level, by period",
         fontsize=14, fontweight="bold", color=ps.TEXT, va="top")
fig.text(0.012, 1 - 0.55 / H, textwrap.fill(
    "SIM deaths by municipality of residence. Expected deaths from the national rates by sex and 5-year age group (80+ "
    "open) of EACH period, so every row is relative to its own national level (registration of dementia grew a lot: "
    "colours do not show change over time). Ratios shrunk towards 1 by Poisson-gamma empirical Bayes (small "
    "municipalities move most). Region values: observed / expected deaths summed over the region (not smoothed). "
    "First period starts in 2000 (municipal population estimates start in 2000).", int(W * 15)),
    fontsize=8.5, color=ps.TEXT2, va="top", linespacing=1.4)
fig.savefig(sm.output.smr_map, dpi=ps.DPI)
plt.close(fig)
# </figure>

# <figure name="exwas_outcomes">
cols = [(o, int(y)) for o in names for y in ecfg["exposome_years"]]
order = [v for v in mapped if v in set(ex["exposure"])]
domain = group_of
label = short
ok = ex[ex["converged"]]
R = ok.pivot_table(index="exposure", columns=["outcome", "exposome_year"], values="rr").reindex(
    index=order, columns=pd.MultiIndex.from_tuples(cols))
M = ok.assign(marked=ok["marked"].astype(int)).pivot_table(index="exposure", columns=["outcome", "exposome_year"],
    values="marked", aggfunc="max").reindex(index=order, columns=pd.MultiIndex.from_tuples(cols)).fillna(0).astype(bool)
L = np.log(R.to_numpy())
lim = np.nanmax(np.abs(L))
rnorm = TwoSlopeNorm(vcenter=0, vmin=-lim, vmax=lim)
n, m = len(order), len(cols)
cell, cw = 0.3, 0.7
left, top, bottom = 3.4, 2.5, 0.4
fig = plt.figure(figsize=(left + m * cw + 0.3, top + n * cell + bottom))
W, H = fig.get_size_inches()
ax = fig.add_axes([left / W, bottom / H, m * cw / W, n * cell / H])
img = DIV(rnorm(np.nan_to_num(L)))
img[np.isnan(L)] = (0.85, 0.85, 0.85, 1)
ax.imshow(img, aspect="auto", interpolation="nearest")
for i in range(n):
    for j in range(m):
        if not np.isnan(L[i, j]):
            ax.text(j, i, f"{R.iat[i, j]:.2f}" + ("*" if M.iat[i, j] else ""), ha="center", va="center",
                    fontsize=7, color="white" if abs(L[i, j]) > 0.6 * lim else ps.TEXT,
                    fontweight="bold" if M.iat[i, j] else "normal")
for j in range(len(ecfg["exposome_years"]), m, len(ecfg["exposome_years"])):
    ax.axvline(j - 0.5, color="white", lw=3)
ax.set_yticks(range(n), [label[v] for v in order], fontsize=8)
ax.set_xticks(range(m), [str(y) for _, y in cols], fontsize=7.5)
ax.xaxis.tick_top()
ax.tick_params(length=0)
ax.grid(False)
for sp in ax.spines.values():
    sp.set_visible(False)
ny = len(ecfg["exposome_years"])
for b, o in enumerate(names):
    ax.text(b * ny + (ny - 1) / 2, -2.2, textwrap.fill(defs[o]["label"], 16), ha="center", va="bottom", fontsize=8,
            fontweight="bold", color=ps.TEXT, linespacing=1.2)
trans = ax.get_yaxis_transform()
start = 0
for dname in dict.fromkeys(domain[v] for v in order):
    k = sum(domain[v] == dname for v in order)
    end = start + k - 1
    x = -2.6 / (m * cw)
    ax.plot([x, x], [start - 0.4, end + 0.4], transform=trans, color=ps.TEXT2, lw=0.7, clip_on=False)
    ax.text(x - 0.05 / (m * cw), (start + end) / 2, textwrap.fill(dname, max(8, int(k * cell / 0.07)),
            break_long_words=False), transform=trans, rotation=90, ha="right", va="center", ma="center",
            fontsize=8, color=ps.TEXT, fontweight="bold")
    if start > 0:
        ax.axhline(start - 0.5, color="white", lw=1.4)
    start = end + 1
fig.text(0.012, 1 - 0.15 / H, "Exposome of earlier census years and mortality above the age-expected level",
         fontsize=12.5, fontweight="bold", color=ps.TEXT, va="top")
fig.text(0.012, 1 - 0.45 / H, textwrap.fill(
    f"Rate ratio of the SMR per 1 SD of the exposure (negative binomial, offset = expected deaths from national sex x "
    f"age rates of {ocfg['period'][0]}-{ocfg['period'][1]}; adjusted for % ill-defined causes and state; cluster-robust "
    f"SE by state). * = Benjamini-Hochberg "
    f"q < {ecfg['alpha']} and RR >= {ecfg['mark_min_rr']} or <= 1/{ecfg['mark_min_rr']}. Grey = not available in that "
    "year or not converged. Associations with socioeconomic level and health-care access largely reflect diagnosis and "
    "certification, not only risk.", int(W * 17)), fontsize=7.2, color=ps.TEXT2, va="top", linespacing=1.35)
fig.savefig(sm.output.exwas, dpi=ps.DPI)
plt.close(fig)
# </figure>
