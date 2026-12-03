"""Age-standardised cancer death rates: crude vs standardised for Brazil by sex, and standardised by
region. Snakemake script; reads results/asr_by_year.tsv (site "All cancers").
"""
import sys

import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.scriptdir)
import plot_style as ps  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()
asr = pd.read_csv(sm.input.asr, sep="\t")
allc = asr[asr["site"] == "All cancers"]
first, last = allc["year"].min(), allc["year"].max()


def style(ax, ymax):
    ax.set_xlim(first - 0.5, last + 0.5)
    ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=10))
    ax.set_ylim(0, ymax * 1.12)
    ax.set_xlabel("Year of death")
    ax.set_ylabel("Cancer deaths per 100,000")
    ax.tick_params(length=0)


# <figure name="asr_vs_crude">
# Colour = sex, line style = measure (solid: age-standardised, dashed: crude)
SEX = {"all": ("Both sexes", ps.TEXT), "male": ("Men", ps.PALETTE[0]), "female": ("Women", ps.PALETTE[1])}
b = allc[allc["area"] == "Brazil"]
fig, ax = plt.subplots(figsize=(10, 5.2))
for sex, (label, colour) in SEX.items():
    s = b[b["sex"] == sex]
    ax.fill_between(s["year"], s["asr_lo"], s["asr_hi"], color=colour, alpha=0.15, linewidth=0)
    ax.plot(s["year"], s["asr"], color=colour, linewidth=2.4 if sex == "all" else 2)
    ax.plot(s["year"], s["crude_rate"], color=colour, linewidth=1.6, linestyle=(0, (5, 2)))
handles = [Line2D([], [], color=c, linewidth=2, label=l) for l, c in SEX.values()]
handles += [Line2D([], [], color=ps.TEXT2, linewidth=2, label="Age-standardised (95% CI band)"),
            Line2D([], [], color=ps.TEXT2, linewidth=1.6, linestyle=(0, (5, 2)), label="Crude")]
ax.legend(handles=handles, frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1), labelcolor=ps.TEXT)
style(ax, b[["asr_hi", "crude_rate"]].max().max())
ps.title(ax, f"Crude and age-standardised cancer death rates, Brazil, {first}–{last}",
         "Standard: Segi–Doll world population · underlying cause ICD-10 C00–C97 · DATASUS SIM and POPSVS")
fig.tight_layout()
fig.savefig(sm.output.crude_vs_asr, dpi=200)
plt.close(fig)
# </figure>

# <figure name="asr_by_region">
REGIONS = ["North", "Northeast", "Southeast", "South", "Center-West"]
STYLE = {"Brazil": dict(color=ps.TEXT, linewidth=2.8, zorder=4)}
STYLE.update({r: dict(color=c, linewidth=2, zorder=3) for r, c in zip(REGIONS, ps.PALETTE)})
a = allc[allc["sex"] == "all"]
fig, ax = plt.subplots(figsize=(10, 5.2))
for area, st in STYLE.items():
    s = a[a["area"] == area]
    ax.plot(s["year"], s["asr"], label=area, **st)
end = a[a["year"] == last].sort_values("asr", ascending=False)
h = {l.get_label(): l for l in ax.get_lines()}
ax.legend([h[x] for x in end["area"]], [f"{x}  ({v:.1f})" for x, v in zip(end["area"], end["asr"])],
          frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1), labelcolor=ps.TEXT,
          title=f"Ordered by {last}", title_fontproperties={"size": 9}, handlelength=1.8)
style(ax, a["asr"].max())
ps.title(ax, f"Age-standardised cancer death rate, Brazil and regions, {first}–{last}",
         "Both sexes · standard: Segi–Doll world population · region of residence")
fig.tight_layout()
fig.savefig(sm.output.region, dpi=200)
plt.close(fig)
# </figure>
