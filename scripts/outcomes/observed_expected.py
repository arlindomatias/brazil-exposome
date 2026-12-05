"""Observed and expected counts per municipality for the outcomes of config `outcomes.definitions` (Snakemake script).

Sources (key `source` of each outcome):
- underlying (default): deaths by underlying cause from data/deaths_municipality_sex_age_cause.tsv.gz (SIM, 3-character
  ICD-10 `codes`, municipality of residence), years of config `outcomes.period`;
- any_mention: deaths with the outcome anywhere on the certificate, data/deaths_multiple_cause.tsv.gz
  (scripts/mortality/sim_multiple_cause_by_municipality.py), same years.
  For both, deaths with unknown sex or age group and codes outside the municipality mesh are counted in the summary and
  left out of the observed counts and the national rates. Expected deaths (indirect standardisation): national rate per
  sex x 5-year age group over the period (deaths / person-years of the mesh municipalities) x the municipality's
  person-years (data/population_municipality_sex_age.tsv.gz, POPSVS, every year of the period);
- census2022: persons with the difficulty (data/census2022_<outcome>.tsv, scripts/outcomes/census_functional_difficulty.py);
  expected = persons aged 2+ x the national crude prevalence (the census does not publish the difficulty types by age,
  so this ratio is NOT age-standardised: the age structure enters the ExWAS as adjusters).
SMR = observed / expected (1 = national level). Empirical Bayes: Poisson-gamma, global prior, Marshall's moments.

Adjusters (data/outcome_adjusters.tsv, one row per municipality): % of ALL deaths of the period with an ill-defined
underlying cause (ICD-10 chapter R, config `outcomes.ill_defined_prefix`; registration quality) and the age structure
of config `outcomes.adjusters_year` (POPSVS: % aged 0-14, 60-69, 70-79, 80+ of the whole population).

Outputs: data/outcome_observed_expected.tsv (outcome, mun, observed, expected, smr, smr_eb, eb_weight),
data/outcome_adjusters.tsv, results/outcome_summary.tsv (per outcome: counts, exclusions, municipalities without cases,
expected and SMR percentiles, SMR by region), results/outcome_national_rates.tsv (SIM outcomes: outcome, sex,
age_group, deaths, person_years, rate per 100,000).
"""
import os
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
mc = pd.read_csv(sm.input.multiple, sep="\t", dtype={"mun": str, "sex": int, "age_group": "float"})
mc = mc[mc["year"].between(y0, y1)]
pop_all = pd.read_csv(sm.input.population, sep="\t", dtype={"mun": str})
pop = pop_all[pop_all["year"].between(y0, y1)]
if sorted(pop["year"].unique()) != list(range(y0, y1 + 1)):
    raise ValueError("population is missing years of the outcome period")
py = pop.groupby(["mun", "sex", "age_group"])["population"].sum().rename("person_years").reset_index()
if set(py["mun"]) != set(mesh):
    raise ValueError("population municipalities differ from the mesh")
census = {os.path.basename(f)[len("census2022_"):-len(".tsv")]: f for f in sm.input.census}

# adjusters: registration quality and age structure
in_mesh = d["mun"].isin(set(mesh))
allc = d[in_mesh].groupby("mun")["deaths"].sum()
ill = d[in_mesh & d["cause"].str.startswith(cfg["ill_defined_prefix"])].groupby("mun")["deaths"].sum()
adj = pd.DataFrame({"deaths_all": allc, "deaths_ill_defined": ill}).reindex(mesh).fillna(0).astype(int)
adj["ill_defined_pct"] = 100 * adj["deaths_ill_defined"] / adj["deaths_all"].where(adj["deaths_all"] > 0)
ay = pop_all[pop_all["year"] == int(cfg["adjusters_year"])].groupby(["mun", "age_group"])["population"].sum().unstack()
tot = ay.sum(axis=1)
for name, lo, hi in [("age_0_14_pct", 0, 14), ("age_60_69_pct", 60, 69), ("age_70_79_pct", 70, 79),
                     ("age_80_plus_pct", 80, 999)]:
    adj[name] = (100 * ay.loc[:, [a for a in ay.columns if lo <= a <= hi]].sum(axis=1) / tot).reindex(mesh).values
adj.index.name = "mun"
adj.reset_index().to_csv(sm.output.adjusters, sep="\t", index=False, float_format="%.4f")
print(f"ill-defined causes {y0}-{y1}: Brazil {100 * adj['deaths_ill_defined'].sum() / adj['deaths_all'].sum():.1f}%"
      f", municipal median {adj['ill_defined_pct'].median():.1f}% (P5 {adj['ill_defined_pct'].quantile(.05):.1f},"
      f" P95 {adj['ill_defined_pct'].quantile(.95):.1f}); age structure {cfg['adjusters_year']} medians: "
      + ", ".join(f"{c} {adj[c].median():.1f}" for c in adj.columns if c.startswith("age_")), file=sys.stderr)


def smooth(t):
    """Poisson-gamma empirical Bayes towards the national level (global prior, Marshall's method of moments)."""
    ok = t["observed"].notna() & (t["expected"] > 0)
    o, e = t.loc[ok, "observed"], t.loc[ok, "expected"]
    m = o.sum() / e.sum()
    s2 = (e * (o / e - m) ** 2).sum() / e.sum() - m / e.mean()
    tau2 = max(s2, 1e-9)
    t["smr_eb"] = (t["observed"] + m ** 2 / tau2) / (t["expected"] + m / tau2)
    t["eb_weight"] = t["expected"] / (t["expected"] + m / tau2)
    return np.sqrt(tau2)


oe_rows, summary, rates_out = [], [], []
for name, o in cfg["definitions"].items():
    source = o.get("source", "underlying")
    row = {"outcome": name, "label": o["label"], "source": source, "period": f"{y0}-{y1}"}
    if source in ("underlying", "any_mention"):
        if source == "underlying":
            x = d[d["cause"].isin(o["codes"])]
            row["codes"] = ",".join(o["codes"])
        else:
            x = mc[mc["outcome"] == name]
            row["codes"] = ",".join(o["any"]) + (f"; excluding any {','.join(o['exclude_any'])}"
                                                  if o.get("exclude_any") else "")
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
        expected = (e["person_years"] * e["rate"]).groupby(e["mun"]).sum().reindex(mesh)
        observed = ok.groupby("mun")["deaths"].sum().reindex(mesh).fillna(0)
        row.update({"count_total": total, "excluded_unknown_sex_or_age": int(x.loc[unk, "deaths"].sum()),
                    "excluded_outside_mesh": int(x.loc[~unk & out_mesh, "deaths"].sum()),
                    "count_used": int(ok["deaths"].sum())})
        if source == "any_mention":
            row["underlying_pct"] = 100 * x["underlying"].sum() / total
    elif source == "census2022":
        c = pd.read_csv(census[name], sep="\t", dtype={"mun": str}).set_index("mun").reindex(mesh)
        prev = c["cases"].sum() / c.loc[c["cases"].notna(), "total"].sum()
        observed, expected = c["cases"], c["total"] * prev
        row.update({"codes": f"SIDRA {o['table']} {o['classification']}; cases {o['cases']}",
                    "count_total": int(c["cases"].sum()), "count_used": int(c["cases"].sum()),
                    "national_prevalence_pct": 100 * prev, "municipalities_missing": int(c["cases"].isna().sum())})
    else:
        raise ValueError(f"{name}: unknown source {source}")
    t = pd.DataFrame({"outcome": name, "mun": mesh.values, "observed": observed.values, "expected": expected.values})
    t["smr"] = t["observed"] / t["expected"]
    if not np.isclose(t["observed"].sum(), t.loc[t["observed"].notna(), "expected"].sum()):
        raise ValueError(f"{name}: observed and expected totals differ")
    prior_sd = smooth(t)
    oe_rows.append(t)
    reg = t.assign(region=t["mun"].str[:2].map(regions)).dropna(subset=["observed"]).groupby("region")[
        ["observed", "expected"]].sum()
    row.update({"municipalities_zero": int((t["observed"] == 0).sum()), "expected_median": t["expected"].median(),
                "expected_lt5_pct": 100 * (t["expected"] < 5).mean(), "smr_p5": t["smr"].quantile(.05),
                "smr_median": t["smr"].median(), "smr_p95": t["smr"].quantile(.95), "eb_prior_sd": prior_sd,
                "smr_eb_p5": t["smr_eb"].quantile(.05), "smr_eb_p95": t["smr_eb"].quantile(.95),
                "eb_weight_median": t["eb_weight"].median()})
    row.update({f"smr_{r.replace('-', '_').lower()}": v for r, v in (reg["observed"] / reg["expected"]).items()})
    summary.append(row)
    print(f"{name} ({source}): {row['count_total']:,} counted; zero in {row['municipalities_zero']} municipalities; "
          f"E median {row['expected_median']:.1f} (E < 5 in {row['expected_lt5_pct']:.0f}%); SMR by region "
          + ", ".join(f"{r} {v:.2f}" for r, v in (reg["observed"] / reg["expected"]).items())
          + (f"; underlying cause in {row['underlying_pct']:.0f}%" if "underlying_pct" in row else "")
          + (f"; national prevalence {row['national_prevalence_pct']:.2f}%" if "national_prevalence_pct" in row else ""),
          file=sys.stderr)

pd.concat(oe_rows).to_csv(sm.output.observed_expected, sep="\t", index=False, float_format="%.6g")
pd.DataFrame(summary).to_csv(sm.output.summary, sep="\t", index=False, float_format="%.4g")
pd.concat(rates_out).to_csv(sm.output.rates, sep="\t", index=False, float_format="%.6g")
