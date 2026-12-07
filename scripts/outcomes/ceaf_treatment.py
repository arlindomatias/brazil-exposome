"""CEAF drug treatment as an indicator of diagnosed disease, next to deaths and SUS admissions (Snakemake script).

User request 2026-12-06 ("analise os novos dados"). The Specialised Component of Pharmaceutical Assistance (CEAF)
dispenses anti-dementia drugs (Alzheimer disease, ICD-10 G30 / F00), anti-parkinsonian drugs (G20), multiple-sclerosis
drugs (G35) and riluzole (G12) free of charge after a specialist diagnosis. Treated patients therefore measure
DIAGNOSED (and treated) disease, independent of the death certificate. If poorer municipalities had fewer deaths
attributed to dementia only because dementia is diagnosed less there, their treatment ratio should be as low as their
death ratio.

Unit: treated person-years = CEAF records (patient-drug-months) / 12 (a patient on two drugs counts twice). Outcomes
and minimum ages: config `outcomes.diagnosis.ceaf_outcomes` (ICD-10 codes of `outcomes.definitions`); periods
`ceaf_periods`. For each period: O/E per municipality (national sex x 5-year-age rates of the period x POPSVS
person-years; ages >= the minimum age), empirical Bayes (Poisson-gamma, Marshall), and the death and admission O/E of
the same years summed from the annual tables (data/<group>/outcome_observed_expected_annual.tsv.gz,
admissions_observed_expected_annual.tsv.gz) with the same EB.

Outputs:
- data/neurodegenerative_diseases/ceaf_observed_expected.tsv: period, outcome, source (ceaf | deaths | admissions), mun,
  observed, expected, ratio, ratio_eb;
- results/neurodegenerative_diseases/ceaf_rates.tsv: year, area (Brazil, regions), outcome, treated (person-years),
  population (ages >= minimum), rate per 100,000;
- results/.../ceaf_regions.tsv: period, outcome, area, O/E of ceaf, deaths, admissions;
- results/.../ceaf_fifths.tsv: period, outcome, fifth (1 = poorest, population-weighted fifths of `fifth_variable` of
  census `fifth_year`), O/E of each source, deaths_per_treated (death O/E / CEAF O/E);
- results/.../ceaf_correlation.tsv: period, outcome, Spearman correlation of the municipal EB ratios ceaf vs deaths,
  ceaf vs admissions, deaths vs admissions (municipalities with >= 5 expected deaths);
- plots/neurodegenerative_diseases/ceaf_treatment.png.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, str(Path(sm.input.style).parent))
import plot_style as ps  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

dcfg = sm.config["outcomes"]["diagnosis"]
defs = sm.config["outcomes"]["definitions"]
OUT = dict(dcfg["ceaf_outcomes"])
periods = [(int(a), int(b)) for a, b in dcfg["ceaf_periods"]]
mesh = pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str})["mun"]
regions = pd.read_csv(sm.input.regions, sep="\t", dtype={"uf": str}).set_index("uf")["region"]
REG = list(ps.REGION_COLOURS)

c = pd.read_csv(sm.input.ceaf, sep="\t", dtype={"mun": str, "icd": str, "drug": str, "tpapac": str})
c = c[c["icd"] != "*"]
pop = pd.read_csv(sm.input.population, sep="\t", dtype={"mun": str})
# every year with dispensing records (the annual rates run to the last CEAF year, not only to the last period)
pop = pop[pop["year"].between(int(c["cmp_year"].min()), int(c["cmp_year"].max()))]


def eb(o, e):
    m = o.sum() / e.sum()
    s2 = (e * (o / e - m) ** 2).sum() / e.sum() - m / e.mean()
    tau2 = max(s2, 1e-9)
    return (o + m ** 2 / tau2) / (e + m / tau2)


rate_rows, oe_rows = [], []
for name, min_age in OUT.items():
    x = c[c["icd"].isin(defs[name]["codes"]) & (c["age_group"] >= min_age)]
    out_mesh = x.loc[~x["mun"].isin(set(mesh)), "records"].sum() / max(x["records"].sum(), 1)
    unknown = x[x["sex"] == 0]["records"].sum()
    print(f"{name}: {x['records'].sum():,} records; outside the mesh {100 * out_mesh:.2f}%, unknown sex {unknown:,}",
          file=sys.stderr)
    x = x[x["mun"].isin(set(mesh)) & (x["sex"] > 0)]
    p = pop[pop["age_group"] >= min_age]
    # annual rates, Brazil and regions
    xt = x.assign(region=x["mun"].str[:2].map(regions))
    pt = p.assign(region=p["mun"].str[:2].map(regions))
    for area, xs, ps_ in [("Brazil", xt, pt)] + [(r, xt[xt["region"] == r], pt[pt["region"] == r]) for r in REG]:
        tr = xs.groupby("cmp_year")["records"].sum() / 12
        po = ps_.groupby("year")["population"].sum()
        t = pd.DataFrame({"treated": tr, "population": po}).dropna()
        for yr, r in t.iterrows():
            rate_rows.append(dict(year=int(yr), area=area, outcome=name, treated=r["treated"],
                                  population=r["population"], rate=1e5 * r["treated"] / r["population"]))
    # O/E per period
    for a, b in periods:
        xs, ps_ = x[x["cmp_year"].between(a, b)], p[p["year"].between(a, b)]
        nat = ((xs.groupby(["sex", "age_group"])["records"].sum() / 12)
               / ps_.groupby(["sex", "age_group"])["population"].sum()).rename("rate").reset_index()
        e = ps_.merge(nat, on=["sex", "age_group"], how="left").fillna({"rate": 0})
        exp = (e["population"] * e["rate"]).groupby(e["mun"]).sum().reindex(mesh).fillna(0)
        obs = (xs.groupby("mun")["records"].sum() / 12).reindex(mesh).fillna(0)
        ok = exp > 0
        t = pd.DataFrame({"period": f"{a}-{b}", "outcome": name, "source": "ceaf", "mun": mesh[ok.to_numpy()].to_numpy(),
                          "observed": obs[ok].to_numpy(), "expected": exp[ok].to_numpy()})
        t["ratio"] = t["observed"] / t["expected"]
        t["ratio_eb"] = eb(t["observed"], t["expected"])
        oe_rows.append(t)
rates = pd.DataFrame(rate_rows)

# deaths and admissions of the same years
for src_name, path in [("deaths", sm.input.deaths_annual), ("admissions", sm.input.admissions_annual)]:
    an = pd.read_csv(path, sep="\t", dtype={"mun": str})
    an = an.rename(columns={"admissions": "observed"}) if "admissions" in an.columns else an
    an = an[an["outcome"].isin(list(OUT))]
    for a, b in periods:
        s = an[an["year"].between(a, b)].groupby(["outcome", "mun"])[["observed", "expected"]].sum().reset_index()
        s = s[s["mun"].isin(set(mesh)) & (s["expected"] > 0)]
        for name, t in s.groupby("outcome"):
            if not len(t):
                continue
            t = t.assign(period=f"{a}-{b}", source=src_name)
            t["ratio"] = t["observed"] / t["expected"]
            t["ratio_eb"] = eb(t["observed"], t["expected"])
            oe_rows.append(t)
oe = pd.concat(oe_rows)[["period", "outcome", "source", "mun", "observed", "expected", "ratio", "ratio_eb"]]
oe.to_csv(sm.output.observed_expected, sep="\t", index=False, float_format="%.6g")
rates.to_csv(sm.output.rates, sep="\t", index=False, float_format="%.6g")

# regions
oe["region"] = oe["mun"].str[:2].map(regions)
g = pd.concat([oe.assign(area="Brazil"), oe.assign(area=oe["region"])])
reg = g.groupby(["period", "outcome", "area", "source"])[["observed", "expected"]].sum()
reg = (reg["observed"] / reg["expected"]).unstack("source").reset_index()
reg.to_csv(sm.output.regions, sep="\t", index=False, float_format="%.4g")

# income fifths (population-weighted, census fifth_year)
long = pd.read_csv(sm.input.exposome, sep="\t", dtype={"mun": str, "year": str})
inc = long[(long["year"] == str(dcfg["fifth_year"])) & (long["variable"] == dcfg["fifth_variable"])]
inc = inc.set_index("mun")["value"].astype(float)
w = pop[pop["year"] == int(dcfg["fifth_year"])].groupby("mun")["population"].sum().reindex(inc.index).fillna(0)
order = inc.sort_values().index
cum = w[order].cumsum() / w.sum()
fifth = pd.Series(np.minimum((cum * 5).apply(np.ceil), 5).astype(int), index=order)
oe["fifth"] = oe["mun"].map(fifth)
f = oe.dropna(subset=["fifth"]).groupby(["period", "outcome", "fifth", "source"])[["observed", "expected"]].sum()
f = (f["observed"] / f["expected"]).unstack("source").reset_index()
f["fifth"] = f["fifth"].astype(int)
f["deaths_per_treated"] = f["deaths"] / f["ceaf"]
f.to_csv(sm.output.fifths, sep="\t", index=False, float_format="%.4g")

# municipal correlations
crow = []
for (per, name), t in oe.groupby(["period", "outcome"]):
    wide = t.pivot(index="mun", columns="source", values="ratio_eb")
    ed = t[t["source"] == "deaths"].set_index("mun")["expected"]
    wide = wide[wide.index.isin(ed[ed >= 5].index)]
    r = dict(period=per, outcome=name, municipalities=len(wide))
    for a, b in [("ceaf", "deaths"), ("ceaf", "admissions"), ("deaths", "admissions")]:
        if a in wide and b in wide:
            ok = wide[[a, b]].dropna()
            r[f"rho_{a}_{b}"] = spearmanr(ok[a], ok[b]).statistic if len(ok) > 10 else np.nan
    crow.append(r)
corr = pd.DataFrame(crow)
corr.to_csv(sm.output.correlation, sep="\t", index=False, float_format="%.4g")
for _, r in corr.iterrows():
    print(r.to_dict(), file=sys.stderr)
print(f.to_string(), file=sys.stderr)

# <figure name="ceaf_treatment">
ps.apply()
FIG = [n for n in ["alzheimer", "parkinson", "multiple_sclerosis"] if n in OUT]
SRC = {"ceaf": ("CEAF treatment", ps.PALETTE[2]), "deaths": ("Deaths", ps.PALETTE[0]),
       "admissions": ("SUS admissions", ps.PALETTE[1])}
lab = {k: v["label"] for k, v in defs.items()}
fig, axes = plt.subplots(2, len(FIG), figsize=(5 * len(FIG), 8.6), squeeze=False)
last = f"{periods[-1][0]}-{periods[-1][1]}"
for j, name in enumerate(FIG):
    ax = axes[0, j]
    r = rates[rates["outcome"] == name]
    for area in REG + ["Brazil"]:
        t = r[r["area"] == area].sort_values("year")
        ax.plot(t["year"], t["rate"], color=ps.REGION_COLOURS.get(area, "black"), lw=2.2 if area == "Brazil" else 1.5,
                label=area)
    ax.set_ylim(bottom=0)
    ages = f"aged {OUT[name]}+" if OUT[name] else "all ages"
    ps.title(ax, lab[name], f"Treated person-years per 100,000 {ages}")
    if j == 0:
        ax.legend(frameon=False, fontsize=8, ncol=2)
    ax = axes[1, j]
    t = f[(f["outcome"] == name) & (f["period"] == last)].set_index("fifth")
    for k, (s, (sl, col)) in enumerate(SRC.items()):
        if s in t:
            ax.bar(t.index + (k - 1) * 0.27, t[s], width=0.27, color=col, label=sl)
    ax.axhline(1, color=ps.REFERENCE, lw=1)
    ax.set_xticks(range(1, 6), ["1\npoorest", "2", "3", "4", "5\nrichest"])
    ps.title(ax, f"By income fifth, {last}", "Observed / expected (national = 1)")
    if j == 0:
        ax.legend(frameon=False, fontsize=8)
fig.tight_layout()
fig.savefig(sm.output.figure, dpi=ps.DPI)
# </figure>
