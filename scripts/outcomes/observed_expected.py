"""Observed and expected deaths per municipality for the outcomes of config `outcomes.definitions`, for each period of
config `outcomes.map_periods` and `outcomes.change.periods`, and for every year of `outcomes.change.annual`
(Snakemake script).

Sources (key `source` of each outcome):
- underlying (default): deaths by underlying cause from data/deaths_municipality_sex_age_cause.tsv.gz (SIM, 3-character
  ICD-10 `codes`, municipality of residence);
- any_mention: deaths with the outcome anywhere on the certificate, data/deaths_multiple_cause.tsv.gz
  (scripts/mortality/sim_multiple_cause_by_municipality.py).
Deaths with unknown sex or age group and codes outside the municipality mesh are counted in the summary and left out of
the observed counts and the national rates. Expected deaths (indirect standardisation): national rate per sex x 5-year
age group over the period (deaths / person-years of the mesh municipalities) x the municipality's person-years
(data/population_municipality_sex_age.tsv.gz, POPSVS, every year of the period). Each period has its own national rates,
so SMR 1 = the national level of that period. Empirical Bayes: Poisson-gamma, global prior, Marshall's moments.

Adjusters (data/outcome_adjusters.tsv, one row per municipality, ExWAS period `outcomes.period` only): % of ALL deaths
of the period with an ill-defined underlying cause (ICD-10 chapter R, config `outcomes.ill_defined_prefix`;
registration quality).

Outputs: data/outcome_observed_expected.tsv (period, outcome, mun, observed, expected, smr, smr_eb, eb_weight),
data/outcome_observed_expected_annual.tsv.gz (year, outcome, mun, observed, expected; national rates of each year),
data/outcome_ill_defined_annual.tsv.gz (year, mun, deaths_all, deaths_ill_defined),
data/outcome_adjusters.tsv, results/outcome_summary.tsv (per period x outcome: counts, exclusions, municipalities
without deaths, expected and SMR percentiles, SMR by region), results/outcome_national_rates.tsv (period, outcome, sex,
age_group, deaths, person_years, rate per 100,000).
"""
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config["outcomes"]
periods = list(dict.fromkeys((int(a), int(b)) for a, b in cfg["map_periods"] + cfg["change"]["periods"]))
a0, a1 = (int(y) for y in cfg["change"]["annual"])
main = tuple(int(y) for y in cfg["period"])
if main not in periods:
    raise ValueError(f"outcomes.period {main} is not one of outcomes.map_periods")
mesh = pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str})["mun"]
mesh_set = set(mesh)
regions = pd.read_csv(sm.input.regions, sep="\t", dtype={"uf": str}).set_index("uf")["region"]
first, last = min([p[0] for p in periods] + [a0]), max([p[1] for p in periods] + [a1])
d_all = pd.read_csv(sm.input.deaths, sep="\t", dtype={"mun": str, "cause": str, "sex": int, "age_group": "float"})
d_all = d_all[d_all["year"].between(first, last)]
mc_all = pd.read_csv(sm.input.multiple, sep="\t", dtype={"mun": str, "sex": int, "age_group": "float"})
pop_all = pd.read_csv(sm.input.population, sep="\t", dtype={"mun": str})


def smooth(t):
    """Poisson-gamma empirical Bayes towards the national level (global prior, Marshall's method of moments)."""
    o, e = t["observed"], t["expected"]
    m = o.sum() / e.sum()
    s2 = (e * (o / e - m) ** 2).sum() / e.sum() - m / e.mean()
    tau2 = max(s2, 1e-9)
    t["smr_eb"] = (t["observed"] + m ** 2 / tau2) / (t["expected"] + m / tau2)
    t["eb_weight"] = t["expected"] / (t["expected"] + m / tau2)
    return np.sqrt(tau2)


oe_rows, summary, rates_out = [], [], []
for y0, y1 in periods:
    label = f"{y0}-{y1}"
    d = d_all[d_all["year"].between(y0, y1)]
    mc = mc_all[mc_all["year"].between(y0, y1)]
    pop = pop_all[pop_all["year"].between(y0, y1)]
    if sorted(pop["year"].unique()) != list(range(y0, y1 + 1)):
        raise ValueError(f"population is missing years of {label}")
    for name, o in cfg["definitions"].items():
        if o.get("source", "underlying") == "any_mention" and sorted(mc["year"].unique()) != list(range(y0, y1 + 1)):
            raise ValueError(f"multiple-cause counts are missing years of {label}")
    py = pop.groupby(["mun", "sex", "age_group"])["population"].sum().rename("person_years").reset_index()
    if set(py["mun"]) != mesh_set:
        raise ValueError("population municipalities differ from the mesh")
    nat = py.groupby(["sex", "age_group"])["person_years"].sum()

    if (y0, y1) == main:
        in_mesh = d["mun"].isin(mesh_set)
        allc = d[in_mesh].groupby("mun")["deaths"].sum()
        ill = d[in_mesh & d["cause"].str.startswith(cfg["ill_defined_prefix"])].groupby("mun")["deaths"].sum()
        adj = pd.DataFrame({"deaths_all": allc, "deaths_ill_defined": ill}).reindex(mesh).fillna(0).astype(int)
        adj["ill_defined_pct"] = 100 * adj["deaths_ill_defined"] / adj["deaths_all"].where(adj["deaths_all"] > 0)
        adj.index.name = "mun"
        adj.reset_index().to_csv(sm.output.adjusters, sep="\t", index=False, float_format="%.4f")
        print(f"ill-defined causes {label}: Brazil {100 * adj['deaths_ill_defined'].sum() / adj['deaths_all'].sum():.1f}%"
              f", municipal median {adj['ill_defined_pct'].median():.1f}%", file=sys.stderr)

    for name, o in cfg["definitions"].items():
        source = o.get("source", "underlying")
        if source == "underlying":
            x = d[d["cause"].isin(o["codes"])]
            codes = ",".join(o["codes"])
        elif source == "any_mention":
            x = mc[mc["outcome"] == name]
            codes = ",".join(o["any"]) + (f"; excluding any {','.join(o['exclude_any'])}" if o.get("exclude_any") else "")
        else:
            raise ValueError(f"{name}: unknown source {source}")
        total = int(x["deaths"].sum())
        unk = (x["sex"] == 0) | x["age_group"].isna()
        out_mesh = ~x["mun"].isin(mesh_set)
        ok = x[~unk & ~out_mesh].assign(age_group=lambda t: t["age_group"].astype(int))
        dsa = ok.groupby(["sex", "age_group"])["deaths"].sum().reindex(nat.index).fillna(0)
        rate = (dsa / nat).rename("rate")
        rates_out.append(pd.DataFrame({"period": label, "outcome": name, "deaths": dsa.astype(int),
                                       "person_years": nat, "rate_per_100k": 1e5 * rate}).reset_index())
        e = py.join(rate, on=["sex", "age_group"])
        expected = (e["person_years"] * e["rate"]).groupby(e["mun"]).sum().reindex(mesh)
        observed = ok.groupby("mun")["deaths"].sum().reindex(mesh).fillna(0)
        t = pd.DataFrame({"period": label, "outcome": name, "mun": mesh.values, "observed": observed.values,
                          "expected": expected.values})
        t["smr"] = t["observed"] / t["expected"]
        if not np.isclose(t["observed"].sum(), t["expected"].sum()):
            raise ValueError(f"{name} {label}: observed and expected totals differ")
        prior_sd = smooth(t)
        oe_rows.append(t)
        reg = t.assign(region=t["mun"].str[:2].map(regions)).groupby("region")[["observed", "expected"]].sum()
        reg = reg["observed"] / reg["expected"]
        row = {"period": label, "outcome": name, "label": o["label"], "source": source, "codes": codes,
               "deaths_total": total, "excluded_unknown_sex_or_age": int(x.loc[unk, "deaths"].sum()),
               "excluded_outside_mesh": int(x.loc[~unk & out_mesh, "deaths"].sum()), "deaths_used": int(ok["deaths"].sum()),
               "municipalities_zero": int((t["observed"] == 0).sum()), "expected_median": t["expected"].median(),
               "expected_lt5_pct": 100 * (t["expected"] < 5).mean(), "smr_p5": t["smr"].quantile(.05),
               "smr_median": t["smr"].median(), "smr_p95": t["smr"].quantile(.95), "eb_prior_sd": prior_sd,
               "smr_eb_p5": t["smr_eb"].quantile(.05), "smr_eb_p95": t["smr_eb"].quantile(.95),
               "eb_weight_median": t["eb_weight"].median()}
        if source == "any_mention":
            row["underlying_pct"] = 100 * x["underlying"].sum() / total
        row.update({f"smr_{r.replace('-', '_').lower()}": v for r, v in reg.items()})
        summary.append(row)
        print(f"{label} {name}: {total:,} deaths; zero in {row['municipalities_zero']} municipalities; E median "
              f"{row['expected_median']:.1f} (E < 5 in {row['expected_lt5_pct']:.0f}%); SMR by region "
              + ", ".join(f"{r} {v:.2f}" for r, v in reg.items())
              + (f"; underlying cause in {row['underlying_pct']:.0f}%" if "underlying_pct" in row else ""),
              file=sys.stderr)



def select(name, o, d, mc):
    """Death records of one outcome (underlying cause or any mention)."""
    if o.get("source", "underlying") == "underlying":
        return d[d["cause"].isin(o["codes"])]
    return mc[mc["outcome"] == name]


# annual observed and expected (national rates of each year) and registration quality per municipality-year
ann, reg_rows = [], []
for year in range(a0, a1 + 1):
    d = d_all[d_all["year"] == year]
    mc = mc_all[mc_all["year"] == year]
    py = pop_all[pop_all["year"] == year].groupby(["mun", "sex", "age_group"])["population"].sum().rename(
        "person_years").reset_index()
    if py.empty:
        raise ValueError(f"no population for {year}")
    nat = py.groupby(["sex", "age_group"])["person_years"].sum()
    in_mesh = d["mun"].isin(mesh_set)
    reg_rows.append(pd.DataFrame({
        "year": year,
        "deaths_all": d[in_mesh].groupby("mun")["deaths"].sum(),
        "deaths_ill_defined": d[in_mesh & d["cause"].str.startswith(cfg["ill_defined_prefix"])].groupby("mun")[
            "deaths"].sum()}).reindex(mesh).fillna({"deaths_all": 0, "deaths_ill_defined": 0}).assign(year=year)
        .rename_axis("mun").reset_index())
    for name, o in cfg["definitions"].items():
        x = select(name, o, d, mc)
        ok = x[(x["sex"] != 0) & x["age_group"].notna() & x["mun"].isin(mesh_set)].assign(
            age_group=lambda t: t["age_group"].astype(int))
        rate = (ok.groupby(["sex", "age_group"])["deaths"].sum().reindex(nat.index).fillna(0) / nat).rename("rate")
        e = py.join(rate, on=["sex", "age_group"])
        ann.append(pd.DataFrame({"year": year, "outcome": name, "mun": mesh.values,
                                 "observed": ok.groupby("mun")["deaths"].sum().reindex(mesh).fillna(0).astype(int).values,
                                 "expected": (e["person_years"] * e["rate"]).groupby(e["mun"]).sum().reindex(mesh).values}))
ann = pd.concat(ann)
ann.to_csv(sm.output.annual, sep="\t", index=False, float_format="%.6g",
           compression={"method": "gzip", "compresslevel": 6, "mtime": 0})
reg = pd.concat(reg_rows)[["year", "mun", "deaths_all", "deaths_ill_defined"]]
reg[["deaths_all", "deaths_ill_defined"]] = reg[["deaths_all", "deaths_ill_defined"]].astype(int)
reg.to_csv(sm.output.registry, sep="\t", index=False, compression={"method": "gzip", "compresslevel": 6, "mtime": 0})
print("annual deaths used: " + "; ".join(f"{n} {int(g['observed'].sum()):,}" for n, g in ann.groupby("outcome",
      sort=False)), file=sys.stderr)

pd.concat(oe_rows).to_csv(sm.output.observed_expected, sep="\t", index=False, float_format="%.6g")
pd.DataFrame(summary).to_csv(sm.output.summary, sep="\t", index=False, float_format="%.4g")
pd.concat(rates_out).to_csv(sm.output.rates, sep="\t", index=False, float_format="%.6g")
