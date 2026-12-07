"""Death-certificate circumstances and content of the neurodegenerative deaths (Snakemake script).

User request 2026-12-06 ("analise os novos dados"). Inputs: data/neurodegenerative_diseases/sim_certificate.tsv.gz and
sim_certificate_lines.tsv.gz (rule sim_certificate). Deaths at ages >= `outcomes.diagnosis.certificate_min_age`.
Groups: all deaths, ill-defined (R00-R99) and the outcomes of `certificate_outcomes` (underlying cause).

Indicators (% of the group's deaths; blank and unknown codes stay in the denominator):
hospital (LOCOCOR 1), home (3), assisted (ASSISTMED 1 = medical assistance during the illness), autopsy (NECROPSIA 1),
attending (ATESTANTE 1 = certified by the attending physician; from 2006), iml_svo (ATESTANTE 3 or 4 = forensic
institute or death verification service; from 2006).

Outputs:
- results/neurodegenerative_diseases/certificate_indicators.tsv: year, area (Brazil, regions), group, deaths,
  indicators;
- results/.../certificate_fifths.tsv: period, group, fifth (population-weighted income fifths as
  scripts/outcomes/ceaf_treatment.py), deaths, indicators;
- results/.../certificate_lines.tsv: period (5-year), outcome, role, line, code, deaths, pct (role underlying: % of the
  outcome's underlying-cause deaths with the code on that line; role mentioned: % of the deaths that mention the outcome
  with another underlying cause), mentioned_per_underlying;
- data/neurodegenerative_diseases/certificate_municipality.tsv: period (the change periods of `outcomes.change`), mun,
  deaths (all deaths at ages >= min), hospital, home, assisted, autopsy (%; the covariates of the diagnosis-adjusted
  change ExWAS);
- plots/neurodegenerative_diseases/certificate_indicators.png.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, str(Path(sm.input.style).parent))
import plot_style as ps  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

cfg = sm.config["outcomes"]
dcfg = cfg["diagnosis"]
MIN = int(dcfg["certificate_min_age"])
GROUPS = ["all", "ill_defined"] + list(dcfg["certificate_outcomes"])
regions = pd.read_csv(sm.input.regions, sep="\t", dtype={"uf": str}).set_index("uf")["region"]
REG = list(ps.REGION_COLOURS)
IND = {"hospital": ("place", ["1"]), "home": ("place", ["3"]), "assisted": ("assisted", ["1"]),
       "autopsy": ("autopsy", ["1"]), "attending": ("certifier", ["1"]), "iml_svo": ("certifier", ["3", "4"])}

c = pd.read_csv(sm.input.circumstances, sep="\t", dtype={"mun": str, "value": str}, keep_default_na=False,
                na_values={"age_group": [""]})
c = c[(c["age_group"] >= MIN) & c["group"].isin(GROUPS)]
c["region"] = c["mun"].str[:2].map(regions)
print(f"{len(c):,} rows at ages >= {MIN}", file=sys.stderr)


def indicators(t, keys):
    """t: rows of one variable each; returns keys + deaths + % per indicator."""
    base = t[t["variable"] == "place"].groupby(keys)["deaths"].sum().rename("deaths")
    out = [base]
    for name, (var, vals) in IND.items():
        s = t[(t["variable"] == var)]
        tot = s.groupby(keys)["deaths"].sum()
        hit = s[s["value"].isin(vals)].groupby(keys)["deaths"].sum().reindex(tot.index).fillna(0)
        pct = 100 * hit / tot
        if var == "certifier":   # field absent before 2006 ("na")
            na = s[s["value"] == "na"].groupby(keys)["deaths"].sum().reindex(tot.index).fillna(0)
            pct = pct.where(na < tot)
        out.append(pct.rename(name))
    return pd.concat(out, axis=1).reset_index()


ind = pd.concat([indicators(c.assign(area="Brazil"), ["year", "area", "group"]),
                 indicators(c.assign(area=c["region"]), ["year", "area", "group"])])
ind.to_csv(sm.output.indicators, sep="\t", index=False, float_format="%.4g")

# income fifths
pop = pd.read_csv(sm.input.population, sep="\t", dtype={"mun": str})
long = pd.read_csv(sm.input.exposome, sep="\t", dtype={"mun": str, "year": str})
inc = long[(long["year"] == str(dcfg["fifth_year"])) & (long["variable"] == dcfg["fifth_variable"])]
inc = inc.set_index("mun")["value"].astype(float)
w = pop[pop["year"] == int(dcfg["fifth_year"])].groupby("mun")["population"].sum().reindex(inc.index).fillna(0)
order = inc.sort_values().index
fifth = pd.Series(np.minimum(np.ceil(w[order].cumsum() / w.sum() * 5), 5).astype(int), index=order)
periods = [(int(a), int(b)) for a, b in cfg["change"]["periods"]]
fr = []
for a, b in periods:
    t = c[c["year"].between(a, b)].assign(period=f"{a}-{b}", fifth=lambda x: x["mun"].map(fifth)).dropna(
        subset=["fifth"])
    fr.append(indicators(t, ["period", "group", "fifth"]))
fifths = pd.concat(fr)
fifths["fifth"] = fifths["fifth"].astype(int)
fifths.to_csv(sm.output.fifths, sep="\t", index=False, float_format="%.4g")

# municipal covariates (all deaths at ages >= MIN)
mr = []
for a, b in periods:
    t = c[c["year"].between(a, b) & (c["group"] == "all")].assign(period=f"{a}-{b}")
    mr.append(indicators(t, ["period", "mun"]).drop(columns=["attending", "iml_svo"]))
pd.concat(mr).to_csv(sm.output.municipality, sep="\t", index=False, float_format="%.4g")

# certificate lines (5-year periods)
li = pd.read_csv(sm.input.lines, sep="\t", dtype={"uf": str, "code": str})
li = li[li["outcome"].isin(dcfg["certificate_outcomes"])]


def five(y):
    return f"{max(y // 5 * 5, 1996)}-{min(y // 5 * 5 + 4, 2024)}"


li["period"] = li["year"].map(five)
lt = li.groupby(["period", "outcome", "role", "line", "code"])["deaths"].sum().reset_index()
men_tot = lt[lt["role"] == "mentioned"].groupby(["period", "outcome"])["deaths"].sum()
# denominators of all ages (the lines table has no age): underlying-cause deaths of the outcome
cir_all = pd.read_csv(sm.input.circumstances, sep="\t", usecols=["year", "group", "variable", "deaths"])
cir_all = cir_all[(cir_all["variable"] == "place")].assign(period=lambda x: x["year"].map(five))
und_tot = cir_all.groupby(["period", "group"])["deaths"].sum()
lt["denominator"] = np.where(lt["role"] == "mentioned",
                             lt.set_index(["period", "outcome"]).index.map(men_tot).to_numpy(),
                             lt.set_index(["period", "outcome"]).index.map(und_tot).to_numpy())
lt["pct"] = 100 * lt["deaths"] / lt["denominator"]
lt["mentioned_per_underlying"] = (lt.set_index(["period", "outcome"]).index.map(men_tot).to_numpy()
                                  / lt.set_index(["period", "outcome"]).index.map(und_tot).to_numpy())
lt = lt.sort_values(["outcome", "period", "role", "line", "deaths"], ascending=[True, True, True, True, False])
lt.to_csv(sm.output.lines, sep="\t", index=False, float_format="%.4g")
for o in dcfg["certificate_outcomes"]:
    for per in sorted(lt["period"].unique()):
        a = lt[(lt["outcome"] == o) & (lt["period"] == per) & (lt["line"] == "A")].head(4)
        m = lt[(lt["outcome"] == o) & (lt["period"] == per) & (lt["role"] == "mentioned")].head(4)
        if len(a) or len(m):
            print(f"{o} {per}: line A " + ", ".join(f"{r.code} {r.pct:.1f}%" for r in a.itertuples())
                  + " | mentioned, underlying " + ", ".join(f"{r.code} {r.pct:.1f}%" for r in m.itertuples()),
                  file=sys.stderr)

# <figure name="certificate_indicators">
ps.apply()
lab = {k: v["label"] for k, v in cfg["definitions"].items()}
lab.update({"all": "All deaths", "ill_defined": "Ill-defined causes"})
col = {"all": "black", "ill_defined": ps.REFERENCE}
col.update({g: ps.PALETTE[i] for i, g in enumerate(dcfg["certificate_outcomes"])})
fig, axes = plt.subplots(2, 2, figsize=(11, 8.6))
br = ind[ind["area"] == "Brazil"]
for ax, var, sub in [(axes[0, 0], "home", "% of deaths at home"),
                     (axes[0, 1], "attending", "% certified by the attending physician")]:
    for g in GROUPS:
        t = br[br["group"] == g].sort_values("year")
        ax.plot(t["year"], t[var], color=col[g], lw=2 if g == "all" else 1.6, label=lab.get(g, g))
    ax.set_ylim(bottom=0)
    ps.title(ax, {"home": "Place of death", "attending": "Certifier"}[var], f"{sub}, Brazil, ages {MIN}+")
axes[0, 0].legend(frameon=False, fontsize=8)
ax = axes[1, 0]
o = dcfg["certificate_outcomes"][1] if len(dcfg["certificate_outcomes"]) > 1 else dcfg["certificate_outcomes"][0]
t = lt[(lt["outcome"] == o) & (lt["line"] == "A") & ~lt["code"].isin(cfg["definitions"][o]["codes"])]
top = t.groupby("code")["deaths"].sum().sort_values(ascending=False).head(6).index
pers = sorted(t["period"].unique())
for i, code in enumerate(top):
    v = t[t["code"] == code].set_index("period")["pct"].reindex(pers).fillna(0)
    ax.plot(range(len(pers)), v, marker="o", color=ps.PALETTE[i % len(ps.PALETTE)], label=code)
ax.set_xticks(range(len(pers)), [p.replace("-", "–\n") for p in pers], fontsize=8)
ps.title(ax, f"Immediate cause, {lab[o]}", "% of the underlying-cause deaths with the code on line A")
ax.legend(frameon=False, fontsize=8, ncol=2)
ax = axes[1, 1]
last = f"{periods[-1][0]}-{periods[-1][1]}"
t = fifths[fifths["period"] == last]
for i, g in enumerate(GROUPS):
    s = t[t["group"] == g].set_index("fifth")["home"]
    ax.plot(s.index, s, marker="o", color=col[g], label=lab.get(g, g))
ax.set_xticks(range(1, 6), ["1\npoorest", "2", "3", "4", "5\nrichest"])
ax.set_ylim(bottom=0)
ps.title(ax, f"Home deaths by income fifth, {last}", f"% of deaths at home, ages {MIN}+")
fig.tight_layout()
fig.savefig(sm.output.figure, dpi=ps.DPI)
# </figure>
