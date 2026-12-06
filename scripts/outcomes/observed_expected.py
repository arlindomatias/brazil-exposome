"""Observed and expected deaths per municipality for the outcomes of config `outcomes.definitions`, for each period of
config `outcomes.map_periods` and `outcomes.change.periods`, and for every year of `outcomes.change.annual`
(Snakemake script).

Sources (key `source` of each outcome):
- underlying (default): deaths by underlying cause from data/deaths_municipality_sex_age_cause.tsv.gz (SIM, 3-character
  ICD-10 `codes`, municipality of residence);
- any_mention: deaths with the outcome anywhere on the certificate, data/neurodegenerative_diseases/deaths_multiple_cause.tsv.gz
  (scripts/mortality/sim_multiple_cause_by_municipality.py).
Deaths with unknown sex or age group and codes outside the municipality mesh are counted in the summary and left out of
the observed counts and the national rates. Expected deaths (indirect standardisation): national rate per sex x 5-year
age group over the period (deaths / person-years of the mesh municipalities) x the municipality's person-years
(data/population_municipality_sex_age.tsv.gz, POPSVS, every year of the period). Each period has its own national rates,
so SMR 1 = the national level of that period. Empirical Bayes: Poisson-gamma, global prior, Marshall's moments.

Source (params.source, scripts/outcomes/source.py): deaths (default, inputs above) or SUS admissions (config
`admissions` over `outcomes`; data/<group>/admissions_municipality_sex_age_cause.tsv.gz = main diagnosis,
admissions_multiple_cause.tsv.gz = main or secondary diagnosis; outputs admissions_* with admissions / sar columns).
Registration adjuster per municipality-year: deaths = ill-defined (R00-R99) and all deaths; admissions = all-cause
admissions observed and expected (national sex x age rates of all admissions of the year), i.e. access to SUS
hospitals.

Outputs: data/neurodegenerative_diseases/outcome_observed_expected.tsv (period, outcome, mun, observed, expected, smr, smr_eb, eb_weight),
data/neurodegenerative_diseases/outcome_observed_expected_annual.tsv.gz (year, outcome, mun, observed, expected; national rates of each year),
data/neurodegenerative_diseases/outcome_ill_defined_annual.tsv.gz (year, mun, deaths_all, deaths_ill_defined),
results/neurodegenerative_diseases/outcome_summary.tsv (per period x outcome: counts, exclusions, municipalities
without deaths, expected and SMR percentiles, SMR by region), results/neurodegenerative_diseases/outcome_national_rates.tsv (period, outcome, sex,
age_group, deaths, person_years, rate per 100,000).
"""
import os
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, os.path.join(sm.scriptdir))
import source as src  # noqa: E402

cfg = src.load(sm)
periods = list(dict.fromkeys((int(a), int(b)) for a, b in cfg["map_periods"] + cfg["change"]["periods"]))
a0, a1 = (int(y) for y in cfg["change"]["annual"])
mesh = pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str})["mun"]
mesh_set = set(mesh)
regions = pd.read_csv(sm.input.regions, sep="\t", dtype={"uf": str}).set_index("uf")["region"]
first, last = min([p[0] for p in periods] + [a0]), max([p[1] for p in periods] + [a1])
d_all = src.read(sm.input.events, cfg, dtype={"mun": str, "cause": str, "sex": int, "age_group": "float"})
d_all = d_all[d_all["year"].between(first, last)]
mc_all = src.read(sm.input.multiple, cfg, dtype={"mun": str, "sex": int, "age_group": "float"})
pop_all = pd.read_csv(sm.input.population, sep="\t", dtype={"mun": str})
# Sex-specific run (rule outcome_observed_expected_sex, param `sex` = male / female): deaths and population of that sex
# only, so the national rates, expected deaths and SMR are within sex (the ill-defined registry output is then
# sex-specific too and is not used downstream). Default: both sexes.
SEX = getattr(sm.params, "sex", "all")
if SEX != "all":
    code = {"male": 1, "female": 2}[SEX]
    d_all, mc_all, pop_all = (t[t["sex"] == code] for t in (d_all, mc_all, pop_all))
    print(f"sex-specific run: {SEX}", file=sys.stderr)


def select(name, o, d, mc):
    """Records of one outcome: underlying cause / main diagnosis given by 3-character `codes` or by code `prefixes`
    ("" = every cause; optional `exclude_prefixes`), or any mention; optional `min_age` (lower bound of the 5-year
    age group, e.g. 60 = ages 60+; used by the control outcomes of config `outcomes.negative_controls`)."""
    source = o.get("source", "underlying")
    if source == "underlying":
        if "codes" in o:
            x = d[d["cause"].isin(o["codes"])]
        else:
            x = d[d["cause"].str.startswith(tuple(o["prefixes"]), na=False)]
            if o.get("exclude_prefixes"):
                x = x[~x["cause"].str.startswith(tuple(o["exclude_prefixes"]), na=False)]
    elif source == "any_mention":
        x = mc[mc["outcome"] == name]
    else:
        raise ValueError(f"{name}: unknown source {source}")
    if o.get("min_age") is not None:
        x = x[x["age_group"] >= float(o["min_age"])]
    return x


def describe(o):
    if o.get("source", "underlying") == "any_mention":
        return ",".join(o["any"]) + (f"; excluding any {','.join(o['exclude_any'])}" if o.get("exclude_any") else "")
    txt = ",".join(o["codes"]) if "codes" in o else (
        "all causes" if o["prefixes"] == [""] else "prefixes " + ",".join(o["prefixes"]))
    if o.get("exclude_prefixes"):
        txt += " except " + ",".join(o["exclude_prefixes"])
    return txt + (f"; ages {o['min_age']}+" if o.get("min_age") is not None else "")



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

    for name, o in cfg["definitions"].items():
        x = select(name, o, d, mc)
        codes, source = describe(o), o.get("source", "underlying")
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
        print(f"{label} {name}: {total:,} {cfg['text']['unit']}; zero in {row['municipalities_zero']} municipalities; "
              f"E median {row['expected_median']:.1f} (E < 5 in {row['expected_lt5_pct']:.0f}%); {cfg['text']['ratio']} "
              f"by region "
              + ", ".join(f"{r} {v:.2f}" for r, v in reg.items())
              + (f"; underlying cause in {row['underlying_pct']:.0f}%" if "underlying_pct" in row else ""),
              file=sys.stderr)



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
    if cfg["adjuster"] == "ill_defined":
        reg_rows.append(pd.DataFrame({
            "year": year,
            "deaths_all": d[in_mesh].groupby("mun")["deaths"].sum(),
            "deaths_ill_defined": d[in_mesh & d["cause"].str.startswith(cfg["ill_defined_prefix"])].groupby("mun")[
                "deaths"].sum()}).reindex(mesh).fillna({"deaths_all": 0, "deaths_ill_defined": 0}).assign(year=year)
            .rename_axis("mun").reset_index())
    else:   # all-cause observed / expected (national sex x age rates of all events of the year)
        okall = d[(d["sex"] != 0) & d["age_group"].notna() & in_mesh].assign(
            age_group=lambda t: t["age_group"].astype(int))
        rate = (okall.groupby(["sex", "age_group"])["deaths"].sum().reindex(nat.index).fillna(0) / nat).rename("rate")
        e = py.join(rate, on=["sex", "age_group"])
        reg_rows.append(pd.DataFrame({
            "year": year, "mun": mesh.values,
            "admissions_all_cause": okall.groupby("mun")["deaths"].sum().reindex(mesh).fillna(0).values,
            "expected_all_cause": (e["person_years"] * e["rate"]).groupby(e["mun"]).sum().reindex(mesh).values}))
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
src.write(ann, sm.output.annual, cfg, float_format="%.6g",
          compression={"method": "gzip", "compresslevel": 6, "mtime": 0})
reg = pd.concat(reg_rows)
if cfg["adjuster"] == "ill_defined":
    reg = reg[["year", "mun", "deaths_all", "deaths_ill_defined"]]
    reg[["deaths_all", "deaths_ill_defined"]] = reg[["deaths_all", "deaths_ill_defined"]].astype(int)
    reg.to_csv(sm.output.registry, sep="\t", index=False,
               compression={"method": "gzip", "compresslevel": 6, "mtime": 0})
else:
    reg["admissions_all_cause"] = reg["admissions_all_cause"].astype(int)
    reg.to_csv(sm.output.registry, sep="\t", index=False, float_format="%.6g",
               compression={"method": "gzip", "compresslevel": 6, "mtime": 0})
    r = reg.groupby("year")[["admissions_all_cause", "expected_all_cause"]].sum()
    print(f"all-cause O/E adjuster: national O/E per year {(r.iloc[:, 0] / r.iloc[:, 1]).round(3).unique()}; "
          f"municipal P5-P95 {(reg.iloc[:, 2] / reg.iloc[:, 3]).quantile([.05, .95]).round(2).tolist()}",
          file=sys.stderr)
print(f"annual {cfg['text']['unit']} used: " + "; ".join(f"{n} {int(g['observed'].sum()):,}" for n, g in ann.groupby("outcome",
      sort=False)), file=sys.stderr)

src.write(pd.concat(oe_rows), sm.output.observed_expected, cfg, float_format="%.6g")
src.write(pd.DataFrame(summary), sm.output.summary, cfg, float_format="%.4g")
src.write(pd.concat(rates_out), sm.output.rates, cfg, float_format="%.6g")
