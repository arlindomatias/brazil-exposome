"""SUS hospital admissions of the neurological outcomes: observed / expected per municipality and yearly age-standardised
rates (Snakemake script).

Admissions: data/sih_admissions/<year>.tsv.gz (scripts/hospital/sih_admissions_year.py; AIH type 1, competence year,
municipality of residence, main diagnosis at 3 characters), outcomes of config `admissions.definitions`. Federal
District codes 53xxxx -> 530010. Admissions with unknown sex or age and codes outside the mesh are counted in the
summary and left out of the rates.
1. Per period of `admissions.periods`: national rate per sex x 5-year age group (80+ open) x the municipality's POPSVS
   person-years = expected; ratio O/E and its empirical-Bayes version (Poisson-gamma, global prior, Marshall's moments).
2. Per year: Segi age-standardised rate per 100,000 (all ages, and 60+ truncated with the Segi weights of those groups
   rescaled), Brazil and regions, with the in-hospital mortality (% of admissions ending in death) and mean stay.
3. Per year: observed / expected per municipality (national sex x age rates of each year) of each outcome and of all
   SUS admissions (all causes: adjuster of the ExWAS for access to SUS hospitals), for the change / trend ExWAS.
Periods = `admissions.periods` + `admissions.change.periods`.
Outputs: data/<group>/admissions_observed_expected_annual.tsv.gz (year, outcome, mun, observed, expected),
data/<group>/admissions_all_cause_annual.tsv.gz (year, mun, num = all-cause admissions, den = expected),
data/<group>/admissions_observed_expected.tsv (period, outcome, mun, observed, expected, ratio, ratio_eb,
eb_weight), results/<group>/admissions_summary.tsv, results/<group>/admissions_asr_by_year.tsv (year, area, outcome,
admissions, asr, asr_lo, asr_hi, asr_trunc, deaths, in_hospital_mortality_pct, mean_days).
"""
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config["admissions"]
defs = cfg["definitions"]
periods = list(dict.fromkeys((int(a), int(b)) for a, b in cfg["periods"] + cfg["change"]["periods"]))
mesh = pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str})["mun"]
mesh_set = set(mesh)
regions = pd.read_csv(sm.input.regions, sep="\t", dtype={"uf": str}).set_index("uf")["region"]
code_of = {c: name for name, o in defs.items() for c in o["codes"]}
all_codes = set(code_of)

# admissions of the outcome codes, every year (one file at a time)
parts, allc = [], []
for path in sm.input.admissions:
    t = pd.read_csv(path, sep="\t", dtype={"mun": str, "diagnosis": str, "age_group": "float"})
    parts.append(t[t["diagnosis"].isin(all_codes)])
    allc.append(t.groupby(["year", "mun", "sex", "age_group"])["admissions"].sum().reset_index())
adm = pd.concat(parts, ignore_index=True)
adm["mun"] = adm["mun"].where(~adm["mun"].str.startswith("53"), "530010")
allc = pd.concat(allc, ignore_index=True)
allc["mun"] = allc["mun"].where(~allc["mun"].str.startswith("53"), "530010")
years = sorted(adm["year"].unique())
pop = pd.concat([c[c["year"].isin(years)] for c in pd.read_csv(sm.input.population, sep="\t", dtype={"mun": str},
                                                               chunksize=2_000_000)])
std = pd.read_csv(sm.input.standard, sep="\t")
std["w"] = std["weight"] / std["weight"].sum()
std["w_trunc"] = np.where(std["age_start"] >= int(cfg["min_age_trunc"]), std["weight"], 0.0)
std["w_trunc"] /= std["w_trunc"].sum()
std = std.drop(columns="age_group").rename(columns={"age_start": "age_group"})[["age_group", "w", "w_trunc"]]
if set(std["age_group"]) != set(pop["age_group"]):
    raise ValueError("standard and population age groups differ")


def records(name):
    """Admissions of one outcome (several codes may overlap between outcomes: select by codes, not by code_of)."""
    return adm[adm["diagnosis"].isin(defs[name]["codes"])]


def smooth(t):
    o, e = t["observed"], t["expected"]
    m = o.sum() / e.sum()
    s2 = (e * (o / e - m) ** 2).sum() / e.sum() - m / e.mean()
    tau2 = max(s2, 1e-9)
    t["ratio_eb"] = (o + m ** 2 / tau2) / (e + m / tau2)
    t["eb_weight"] = e / (e + m / tau2)
    return np.sqrt(tau2)


oe_rows, summary = [], []
for y0, y1 in periods:
    label = f"{y0}-{y1}"
    py = pop[pop["year"].between(y0, y1)]
    if sorted(py["year"].unique()) != list(range(y0, y1 + 1)):
        raise ValueError(f"population is missing years of {label}")
    py = py.groupby(["mun", "sex", "age_group"])["population"].sum().rename("person_years").reset_index()
    nat = py.groupby(["sex", "age_group"])["person_years"].sum()
    for name, o in defs.items():
        x = records(name)
        x = x[x["year"].between(y0, y1)]
        if sorted(x["year"].unique()) != list(range(y0, y1 + 1)):
            raise ValueError(f"{name}: admissions missing years of {label}")
        unk = (x["sex"] == 0) | x["age_group"].isna()
        out_mesh = ~x["mun"].isin(mesh_set)
        ok = x[~unk & ~out_mesh].assign(age_group=lambda t: t["age_group"].astype(int))
        rate = (ok.groupby(["sex", "age_group"])["admissions"].sum().reindex(nat.index).fillna(0) / nat).rename("rate")
        e = py.join(rate, on=["sex", "age_group"])
        expected = (e["person_years"] * e["rate"]).groupby(e["mun"]).sum().reindex(mesh)
        observed = ok.groupby("mun")["admissions"].sum().reindex(mesh).fillna(0)
        t = pd.DataFrame({"period": label, "outcome": name, "mun": mesh.values, "observed": observed.values,
                          "expected": expected.values})
        t["ratio"] = t["observed"] / t["expected"]
        prior_sd = smooth(t)
        oe_rows.append(t)
        reg = t.assign(region=t["mun"].str[:2].map(regions)).groupby("region")[["observed", "expected"]].sum()
        reg = reg["observed"] / reg["expected"]
        row = dict(period=label, outcome=name, label=o["label"], codes=",".join(o["codes"]),
                   admissions_total=int(x["admissions"].sum()),
                   excluded_unknown_sex_or_age=int(x.loc[unk, "admissions"].sum()),
                   excluded_outside_mesh=int(x.loc[~unk & out_mesh, "admissions"].sum()),
                   admissions_used=int(ok["admissions"].sum()), in_hospital_deaths=int(x["deaths"].sum()),
                   in_hospital_mortality_pct=100 * x["deaths"].sum() / x["admissions"].sum(),
                   mean_days=x["days"].sum() / x["admissions"].sum(),
                   crude_rate_per_100k_year=1e5 * ok["admissions"].sum() / nat.sum(),
                   municipalities_zero=int((t["observed"] == 0).sum()), expected_median=t["expected"].median(),
                   eb_prior_sd=prior_sd, ratio_eb_p5=t["ratio_eb"].quantile(.05),
                   ratio_eb_p95=t["ratio_eb"].quantile(.95), eb_weight_median=t["eb_weight"].median())
        row.update({f"ratio_{r.replace('-', '_').lower()}": v for r, v in reg.items()})
        summary.append(row)
        print(f"{label} {name}: {row['admissions_total']:,} admissions ({row['crude_rate_per_100k_year']:.1f} per "
              f"100,000/yr), in-hospital mortality {row['in_hospital_mortality_pct']:.1f}%; O/E by region "
              + ", ".join(f"{r} {v:.2f}" for r, v in reg.items()), file=sys.stderr)


def annual_oe(x):
    """Observed and expected admissions per municipality and year (national sex x age rates of each year)."""
    x = x[(x["sex"] != 0) & x["age_group"].notna() & x["mun"].isin(mesh_set)]
    obs = x.groupby(["year", "sex", "age_group"])["admissions"].sum()
    nat = pop.groupby(["year", "sex", "age_group"])["population"].sum()
    rate = (obs.reindex(nat.index).fillna(0) / nat).rename("rate")
    e = pop.join(rate, on=["year", "sex", "age_group"])
    e = (e["population"] * e["rate"]).groupby([e["year"], e["mun"]]).sum().rename("expected")
    o = x.groupby(["year", "mun"])["admissions"].sum().rename("observed")
    return pd.concat([o, e], axis=1).fillna({"observed": 0}).reset_index()


ann = pd.concat([annual_oe(records(name)).assign(outcome=name) for name in defs])
ann[["year", "outcome", "mun", "observed", "expected"]].to_csv(
    sm.output.annual, sep="\t", index=False, float_format="%.6g",
    compression={"method": "gzip", "compresslevel": 6, "mtime": 0})
# adjuster for the ExWAS: all-cause SUS admissions O/E of the municipality-year (access / dependence on SUS)
acc = annual_oe(allc).rename(columns={"observed": "num", "expected": "den"})
acc[["year", "mun", "num", "den"]].to_csv(sm.output.access, sep="\t", index=False, float_format="%.6g",
                                          compression={"method": "gzip", "compresslevel": 6, "mtime": 0})
print(f"all-cause admissions O/E (access adjuster): P5 {(acc['num'] / acc['den']).quantile(.05):.2f}, P95 "
      f"{(acc['num'] / acc['den']).quantile(.95):.2f}", file=sys.stderr)
pd.concat(oe_rows).to_csv(sm.output.observed_expected, sep="\t", index=False, float_format="%.6g")
pd.DataFrame(summary).to_csv(sm.output.summary, sep="\t", index=False, float_format="%.5g")

# yearly age-standardised rates, Brazil and regions (mesh municipalities, known sex and age)
pop_r = pop[pop["mun"].isin(mesh_set)].assign(region=lambda t: t["mun"].str[:2].map(regions))
p_area = pd.concat([pop_r.groupby(["year", "age_group"])["population"].sum().reset_index().assign(area="Brazil"),
                    pop_r.groupby(["year", "region", "age_group"])["population"].sum().reset_index()
                    .rename(columns={"region": "area"})])
rows = []
for name in defs:
    x = records(name)
    ok = x[(x["sex"] != 0) & x["age_group"].notna() & x["mun"].isin(mesh_set)].assign(
        region=lambda t: t["mun"].str[:2].map(regions), age_group=lambda t: t["age_group"].astype(int))
    cols = ["admissions", "deaths", "days"]
    d_area = pd.concat([ok.groupby(["year", "age_group"])[cols].sum().reset_index().assign(area="Brazil"),
                        ok.groupby(["year", "region", "age_group"])[cols].sum().reset_index()
                        .rename(columns={"region": "area"})])
    g = p_area.merge(d_area, on=["year", "area", "age_group"], how="left").fillna({c: 0 for c in cols})
    g = g.merge(std, on="age_group")
    g["r"] = g["admissions"] / g["population"]
    agg = g.assign(wr=g["w"] * g["r"], v=g["w"] ** 2 * g["admissions"] / g["population"] ** 2,
                   wrt=g["w_trunc"] * g["r"]).groupby(["year", "area"]).agg(
        admissions=("admissions", "sum"), deaths=("deaths", "sum"), days=("days", "sum"), asr=("wr", "sum"),
        var=("v", "sum"), asr_trunc=("wrt", "sum")).reset_index()
    se = np.sqrt(agg["var"])
    agg["asr_lo"] = 1e5 * np.maximum(agg["asr"] - 1.96 * se, 0)
    agg["asr_hi"] = 1e5 * (agg["asr"] + 1.96 * se)
    agg["asr"] *= 1e5
    agg["asr_trunc"] *= 1e5
    agg["in_hospital_mortality_pct"] = 100 * agg["deaths"] / agg["admissions"]
    agg["mean_days"] = agg["days"] / agg["admissions"]
    rows.append(agg.drop(columns=["var", "days"]).assign(outcome=name))
    b = agg[agg["area"] == "Brazil"].set_index("year")
    print(f"{name}: ASR Brazil {b['asr'].iloc[0]:.2f} ({b.index[0]}) -> {b['asr'].iloc[-1]:.2f} ({b.index[-1]}); 60+ "
          f"{b['asr_trunc'].iloc[0]:.1f} -> {b['asr_trunc'].iloc[-1]:.1f}", file=sys.stderr)
out = pd.concat(rows)[["year", "area", "outcome", "admissions", "asr", "asr_lo", "asr_hi", "asr_trunc", "deaths",
                       "in_hospital_mortality_pct", "mean_days"]]
out.to_csv(sm.output.asr, sep="\t", index=False, float_format="%.5g")
