"""Observed and expected deaths per municipality for the outcomes of config `outcomes.definitions` (Snakemake script).

Deaths: data/deaths_municipality_sex_age_cause.tsv.gz (SIM underlying cause, 3-character ICD-10, municipality of
residence), years of config `outcomes.period`. Deaths with unknown sex or age group and codes outside the municipality
mesh are counted in the exclusion table and left out of both the observed counts and the national rates. Expected
deaths (indirect standardisation): national rate per sex x 5-year age group over the period (deaths / person-years of
the mesh municipalities) x the municipality's person-years (data/population_municipality_sex_age.tsv.gz, POPSVS, every
year of the period). SMR = observed / expected (1 = national level for the same age and sex structure).

Registration quality: % of ALL deaths (any sex, age) of the municipality in the period whose underlying cause is
ill-defined (ICD-10 chapter R, config `outcomes.ill_defined_prefix`).

Outputs: data/outcome_observed_expected.tsv (outcome, mun, observed, expected, smr, smr_eb, eb_weight;
empirical Bayes: Poisson-gamma, global prior by Marshall's method of moments), data/municipality_ill_defined.tsv
(mun, deaths_all, deaths_ill_defined, ill_defined_pct), results/outcome_summary.tsv (per outcome: deaths, exclusions,
municipalities without deaths, expected and SMR percentiles, SMR by region), results/outcome_national_rates.tsv
(outcome, sex, age_group, deaths, person_years, rate per 100,000).
"""
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config["outcomes"]
y0, y1 = (int(y) for y in cfg["period"])
mesh = pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str})["mun"]
regions = pd.read_csv(sm.input.regions, sep="\t", dtype={"uf": str}).set_index("uf")["region"]

d = pd.read_csv(sm.input.deaths, sep="\t", dtype={"mun": str, "cause": str, "sex": int, "age_group": "float"})
d = d[d["year"].between(y0, y1)]
pop = pd.read_csv(sm.input.population, sep="\t", dtype={"mun": str})
pop = pop[pop["year"].between(y0, y1)]
if sorted(pop["year"].unique()) != list(range(y0, y1 + 1)):
    raise ValueError("population is missing years of the outcome period")
py = pop.groupby(["mun", "sex", "age_group"])["population"].sum().rename("person_years").reset_index()
if set(py["mun"]) != set(mesh):
    raise ValueError("population municipalities differ from the mesh")

in_mesh = d["mun"].isin(set(mesh))
allc = d[in_mesh].groupby("mun")["deaths"].sum()
ill = d[in_mesh & d["cause"].str.startswith(cfg["ill_defined_prefix"])].groupby("mun")["deaths"].sum()
ill_t = pd.DataFrame({"deaths_all": allc, "deaths_ill_defined": ill}).reindex(mesh).fillna(0).astype(int)
ill_t["ill_defined_pct"] = 100 * ill_t["deaths_ill_defined"] / ill_t["deaths_all"].where(ill_t["deaths_all"] > 0)
ill_t.index.name = "mun"
ill_t.reset_index().to_csv(sm.output.ill_defined, sep="\t", index=False, float_format="%.4f")
print(f"ill-defined causes {y0}-{y1}: Brazil {100 * ill_t['deaths_ill_defined'].sum() / ill_t['deaths_all'].sum():.1f}%"
      f", municipal median {ill_t['ill_defined_pct'].median():.1f}% (P5 {ill_t['ill_defined_pct'].quantile(.05):.1f},"
      f" P95 {ill_t['ill_defined_pct'].quantile(.95):.1f})", file=sys.stderr)

oe_rows, summary, rates_out = [], [], []
for name, o in cfg["definitions"].items():
    x = d[d["cause"].isin(o["codes"])]
    total = int(x["deaths"].sum())
    unk = (x["sex"] == 0) | x["age_group"].isna()
    out_mesh = ~x["mun"].isin(set(mesh))
    ok = x[~unk & ~out_mesh].assign(age_group=lambda t: t["age_group"].astype(int))
    dsa = ok.groupby(["sex", "age_group"])["deaths"].sum()
    nat = py.groupby(["sex", "age_group"])["person_years"].sum()
    rate = (dsa.reindex(nat.index).fillna(0) / nat).rename("rate")
    rates_out.append(pd.DataFrame({"outcome": name, "deaths": dsa.reindex(nat.index).fillna(0).astype(int),
                                   "person_years": nat, "rate_per_100k": 1e5 * rate}).reset_index())
    e = py.join(rate, on=["sex", "age_group"])
    expected = (e["person_years"] * e["rate"]).groupby(e["mun"]).sum()
    observed = ok.groupby("mun")["deaths"].sum().reindex(mesh).fillna(0).astype(int)
    t = pd.DataFrame({"outcome": name, "mun": mesh.values, "observed": observed.values,
                      "expected": expected.reindex(mesh).values})
    t["smr"] = t["observed"] / t["expected"]
    # Poisson-gamma empirical Bayes towards the national level (Marshall's method of moments, global prior)
    m = t["observed"].sum() / t["expected"].sum()
    s2 = (t["expected"] * (t["smr"] - m) ** 2).sum() / t["expected"].sum() - m / t["expected"].mean()
    tau2 = max(s2, 1e-9)
    t["smr_eb"] = (t["observed"] + m ** 2 / tau2) / (t["expected"] + m / tau2)
    t["eb_weight"] = t["expected"] / (t["expected"] + m / tau2)
    if not np.isclose(t["observed"].sum(), t["expected"].sum()):
        raise ValueError(f"{name}: observed and expected totals differ")
    oe_rows.append(t)
    reg = t.assign(region=t["mun"].str[:2].map(regions)).groupby("region")[["observed", "expected"]].sum()
    row = {"outcome": name, "label": o["label"], "codes": ",".join(o["codes"]), "period": f"{y0}-{y1}",
           "deaths_total": total, "excluded_unknown_sex_or_age": int(x.loc[unk, "deaths"].sum()),
           "excluded_outside_mesh": int(x.loc[~unk & out_mesh, "deaths"].sum()), "deaths_used": int(ok["deaths"].sum()),
           "municipalities_zero": int((t["observed"] == 0).sum()), "expected_median": t["expected"].median(),
           "expected_lt5_pct": 100 * (t["expected"] < 5).mean(),
           "smr_p5": t["smr"].quantile(.05), "smr_median": t["smr"].median(), "smr_p95": t["smr"].quantile(.95),
           "eb_prior_sd": np.sqrt(tau2), "smr_eb_p5": t["smr_eb"].quantile(.05),
           "smr_eb_p95": t["smr_eb"].quantile(.95), "eb_weight_median": t["eb_weight"].median()}
    row.update({f"smr_{r.replace('-', '_').lower()}": v for r, v in (reg["observed"] / reg["expected"]).items()})
    summary.append(row)
    print(f"{name}: {total:,} deaths ({row['excluded_unknown_sex_or_age']} unknown sex/age, "
          f"{row['excluded_outside_mesh']} outside the mesh); zero in {row['municipalities_zero']} municipalities; "
          f"E median {row['expected_median']:.1f} (E < 5 in {row['expected_lt5_pct']:.0f}%); SMR by region "
          + ", ".join(f"{r} {v:.2f}" for r, v in (reg["observed"] / reg["expected"]).items()), file=sys.stderr)

pd.concat(oe_rows).to_csv(sm.output.observed_expected, sep="\t", index=False, float_format="%.6g")
pd.DataFrame(summary).to_csv(sm.output.summary, sep="\t", index=False, float_format="%.4g")
pd.concat(rates_out).to_csv(sm.output.rates, sep="\t", index=False, float_format="%.6g")
