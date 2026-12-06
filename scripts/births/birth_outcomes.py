"""Observed and expected live-birth outcomes per municipality, standardised for the mother's age (Snakemake script).

For each indicator of config `births.indicators` (numerator column of data/births_municipality_mother_age.tsv.gz, or a
group of 3-character Q codes of data/birth_anomalies_municipality.tsv.gz) and each period of `births.periods`:
- national proportion per mother's 5-year age group = numerator / denominator over the mesh municipalities (unknown
  mother's age = one more group, so observed and expected totals match);
- expected = sum over age groups of the municipality's denominator x the national proportion (indirect
  standardisation; births with unknown mother's age form their own group), observed = numerator; ratio O/E (1 = national level for that maternal age structure) and an
  empirical-Bayes ratio (Poisson-gamma, global prior, Marshall's moments, as the death SMR);
- codes outside the mesh (incl. xx0000) are left out and counted in the summary.
Yearly crude proportions for Brazil and regions (mesh municipalities) are written for the trend figure.

Per year (for the change / trend ExWAS): observed / expected per municipality with each year's national maternal-age
proportions, and the % of births with an unknown value of the indicator's field (weight, gestation, Apgar; anomaly
field for the anomaly indicators) as registration adjuster. Periods = `births.periods` + `births.change.periods`.
Outputs: data/births/birth_observed_expected_annual.tsv.gz (year, outcome, mun, observed, expected),
data/births/birth_unknown_annual.tsv.gz (year, mun, outcome, num = births with unknown value, den = births),
data/births/birth_observed_expected.tsv (period, indicator, mun, denominator, observed, expected, ratio,
ratio_eb, eb_weight), results/births/birth_outcome_summary.tsv (period x indicator: counts, %, exclusions, EB prior,
O/E by region), results/births/birth_indicators_by_year.tsv (year, area, indicator, numerator, denominator, pct),
results/births/birth_national_proportions.tsv (period, indicator, mother_age_group, numerator, denominator, pct).
"""
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config["births"]
periods = list(dict.fromkeys((int(a), int(b)) for a, b in cfg["periods"] + cfg["change"]["periods"]))
mesh = pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str})["mun"]
mesh_set = set(mesh)
regions = pd.read_csv(sm.input.regions, sep="\t", dtype={"uf": str}).set_index("uf")["region"]
b = pd.read_csv(sm.input.births, sep="\t", dtype={"mun": str, "mother_age_group": "float"})
a = pd.read_csv(sm.input.anomalies, sep="\t", dtype={"mun": str, "mother_age_group": "float"})
AGE_UNKNOWN = -1
b["mother_age_group"] = b["mother_age_group"].fillna(AGE_UNKNOWN).astype(int)
a["mother_age_group"] = a["mother_age_group"].fillna(AGE_UNKNOWN).astype(int)
KEYS = ["year", "mun", "mother_age_group"]


def counts(name, o):
    """year x mun x mother_age_group table with numerator and denominator of one indicator."""
    den = b[KEYS + [o["denominator"]]].rename(columns={o["denominator"]: "denominator"})
    if "codes" in o:
        num = a[a["code"].isin(o["codes"])].groupby(KEYS)["births"].sum().rename("numerator")
        t = den.join(num, on=KEYS)
        t["numerator"] = t["numerator"].fillna(0)
        orphan = num.drop(t.set_index(KEYS).index, errors="ignore").sum()
        if orphan:
            raise ValueError(f"{name}: {orphan} anomaly births without a births row")
    else:
        t = den.assign(numerator=b[o["numerator"]])
    return t


def smooth(t):
    """Poisson-gamma empirical Bayes towards the national level (global prior, Marshall's method of moments)."""
    t = t[t["expected"] > 0]
    o, e = t["observed"], t["expected"]
    m = o.sum() / e.sum()
    s2 = (e * (o / e - m) ** 2).sum() / e.sum() - m / e.mean()
    tau2 = max(s2, 1e-9)
    return m, tau2


oe_rows, summary, nat_rows, year_rows, ann_rows, reg_rows = [], [], [], [], [], []
for name, o in cfg["indicators"].items():
    c = counts(name, o)
    inside = c["mun"].isin(mesh_set)
    ci = c[inside].assign(region=lambda t: t["mun"].str[:2].map(regions))
    # annual observed / expected (national maternal-age proportions of each year), for the trend ExWAS
    nat_y = ci.groupby(["year", "mother_age_group"])[["numerator", "denominator"]].sum()
    prop_y = (nat_y["numerator"] / nat_y["denominator"]).fillna(0).rename("prop")
    a_y = ci.join(prop_y, on=["year", "mother_age_group"]).assign(expected=lambda t: t["denominator"] * t["prop"])
    ann_rows.append(a_y.groupby(["year", "mun"])[["numerator", "expected"]].sum().rename(
        columns={"numerator": "observed"}).reset_index().assign(outcome=name))
    # registration adjuster: % of births with an unknown value of the indicator's field
    known = o["denominator"] if o["denominator"] != "births" else "anomaly_known"
    r = b[b["mun"].isin(mesh_set)].groupby(["year", "mun"])[["births", known]].sum()
    reg_rows.append(pd.DataFrame({"num": r["births"] - r[known], "den": r["births"]}).reset_index().assign(
        outcome=name))
    y = pd.concat([ci.groupby("year")[["numerator", "denominator"]].sum().assign(area="Brazil"),
                   ci.groupby(["year", "region"])[["numerator", "denominator"]].sum().reset_index("region")
                   .rename(columns={"region": "area"})]).reset_index()
    y["pct"] = 100 * y["numerator"] / y["denominator"]
    year_rows.append(y.assign(indicator=name))
    for y0, y1 in periods:
        label = f"{y0}-{y1}"
        p = ci[ci["year"].between(y0, y1)]
        if sorted(p["year"].unique()) != list(range(y0, y1 + 1)):
            raise ValueError(f"{name}: births missing years of {label}")
        nat = p.groupby("mother_age_group")[["numerator", "denominator"]].sum()
        prop = (nat["numerator"] / nat["denominator"]).fillna(0)
        nat_rows.append(nat.assign(pct=100 * nat["numerator"] / nat["denominator"], period=label, indicator=name)
                        .reset_index())
        m = p.groupby(["mun", "mother_age_group"])[["numerator", "denominator"]].sum().reset_index()
        m["expected"] = m["denominator"] * m["mother_age_group"].map(prop)
        g = m.groupby("mun")[["denominator", "numerator", "expected"]].sum().reindex(mesh).fillna(0)
        t = pd.DataFrame({"period": label, "indicator": name, "mun": mesh.values,
                          "denominator": g["denominator"].values, "observed": g["numerator"].values,
                          "expected": g["expected"].values})
        if not np.isclose(t["observed"].sum(), t["expected"].sum()):
            raise ValueError(f"{name} {label}: observed and expected totals differ")
        t["ratio"] = t["observed"] / t["expected"].where(t["expected"] > 0)
        mu, tau2 = smooth(t)
        t["ratio_eb"] = (t["observed"] + mu ** 2 / tau2) / (t["expected"] + mu / tau2)
        t["eb_weight"] = t["expected"] / (t["expected"] + mu / tau2)
        t.loc[t["expected"] <= 0, ["ratio_eb", "eb_weight"]] = np.nan
        oe_rows.append(t)
        reg = t.assign(region=t["mun"].str[:2].map(regions)).groupby("region")[["observed", "expected"]].sum()
        reg = reg["observed"] / reg["expected"]
        out = c[~inside & c["year"].between(y0, y1)]
        row = dict(period=label, indicator=name, label=o["label"], numerator=int(t["observed"].sum()),
                   denominator=int(t["denominator"].sum()),
                   pct=100 * t["observed"].sum() / t["denominator"].sum(),
                   per_10000=1e4 * t["observed"].sum() / t["denominator"].sum(),
                   excluded_outside_mesh=int(out["numerator"].sum()),
                   unknown_mother_age_pct=100 * nat.loc[AGE_UNKNOWN, "denominator"] / nat["denominator"].sum()
                   if AGE_UNKNOWN in nat.index else 0.0,
                   municipalities_zero=int((t["observed"] == 0).sum()), expected_median=t["expected"].median(),
                   eb_prior_sd=np.sqrt(tau2), ratio_eb_p5=t["ratio_eb"].quantile(.05),
                   ratio_eb_p95=t["ratio_eb"].quantile(.95))
        row.update({f"ratio_{r.replace('-', '_').lower()}": v for r, v in reg.items()})
        summary.append(row)
        print(f"{label} {name}: {row['numerator']:,} / {row['denominator']:,} = {row['pct']:.2f}%; EB prior SD "
              f"{row['eb_prior_sd']:.3f}; O/E by region " + ", ".join(f"{r} {v:.2f}" for r, v in reg.items()),
              file=sys.stderr)

gz = {"method": "gzip", "compresslevel": 6, "mtime": 0}
pd.concat(ann_rows)[["year", "outcome", "mun", "observed", "expected"]].to_csv(
    sm.output.annual, sep="\t", index=False, float_format="%.6g", compression=gz)
pd.concat(reg_rows)[["year", "mun", "outcome", "num", "den"]].to_csv(sm.output.registry, sep="\t", index=False,
                                                                       compression=gz)
oe = pd.concat(oe_rows)
oe.to_csv(sm.output.observed_expected, sep="\t", index=False, float_format="%.6g")
pd.DataFrame(summary).to_csv(sm.output.summary, sep="\t", index=False, float_format="%.5g")
yr = pd.concat(year_rows)[["year", "area", "indicator", "numerator", "denominator", "pct"]]
yr.to_csv(sm.output.by_year, sep="\t", index=False, float_format="%.5g")
nat = pd.concat(nat_rows)
nat["mother_age_group"] = nat["mother_age_group"].replace(AGE_UNKNOWN, np.nan).astype("Int64")
nat[["period", "indicator", "mother_age_group", "numerator", "denominator", "pct"]].to_csv(
    sm.output.national, sep="\t", index=False, float_format="%.5g")
