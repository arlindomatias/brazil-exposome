"""Yearly age-standardised death rates (direct method) of the outcomes, Brazil and regions, by sex (Snakemake script).

Series: every outcome of config `outcomes.definitions` (underlying cause or any mention, as in observed_expected.py)
plus the reference series of config `outcomes.asr.reference` (underlying cause codes starting with any of `prefixes`;
"" = all causes), for the years of `outcomes.asr.years`.
Deaths: data/deaths_municipality_sex_age_cause.tsv.gz (SIM, residence) and
data/neurodegenerative_diseases/deaths_multiple_cause.tsv.gz; the state is the first two digits of the municipality of
residence, so deaths coded to an unknown municipality of a known state (xx0000) count for that state and its region.
Population: data/population_municipality_sex_age.tsv.gz (POPSVS, 5-year groups, 80+ open).
Standard: config `outcomes.asr.standard` (Segi-Doll world standard, same 5-year groups up to 80+).
Deaths with unknown age are left out of every rate; deaths with unknown sex count only in sex = "all"; both are
written to the exclusions table.
Source (params.source, scripts/outcomes/source.py): deaths or SUS admissions (main diagnosis, compact table of
scripts/hospital/sih_admissions_cause.py; years and reference series as config `admissions`); admission files are written
with `admissions` in place of `deaths`.

ASR = sum_i w_i d_i / p_i x 100,000 (w_i = standard weights summing to 1); Var = sum_i w_i^2 d_i / p_i^2 (Poisson
deaths); 95% CI = ASR +/- 1.96 SE, floored at 0. The truncated ASR of the ages >= `outcomes.asr.truncated_from`
(weights of those groups rescaled to 1) is written too: almost all neurodegenerative deaths happen after 60 and the
Segi standard gives the 80+ group only 1% of the weight.
"""
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.scriptdir)
import source as src  # noqa: E402

cfg = src.load(sm)
UNIT = cfg["text"]["unit"]
acfg = cfg["asr"]
y0, y1 = (int(y) for y in acfg["years"])
regions = pd.read_csv(sm.input.regions, sep="\t", dtype={"uf": str}).set_index("uf")["region"]
std = pd.read_csv(sm.input.standard, sep="\t")
std["w"] = std["weight"] / std["weight"].sum()
trunc = int(acfg["truncated_from"])
std["w_trunc"] = np.where(std["age_start"] >= trunc, std["weight"], 0.0)
std["w_trunc"] /= std["w_trunc"].sum()
std = std.drop(columns="age_group").rename(columns={"age_start": "age_group"})[["age_group", "w", "w_trunc"]]



def by_state(df, keys, value):
    """Sum over the municipalities of each state (uf = first two digits of the municipality code)."""
    df = df[df["year"].between(y0, y1)].assign(uf=lambda t: t["mun"].str[:2])
    return df.groupby(["year", "uf"] + keys, as_index=False, dropna=False)[value].sum()


# The death table has ~21 million rows: read in chunks and keep state-level sums only (15 GB machine)
d_all = pd.concat([by_state(src.from_source(c, cfg), ["sex", "age_group", "cause"], "deaths") for c in pd.read_csv(
    sm.input.events, sep="\t", dtype={"mun": str, "cause": str, "sex": "int8", "age_group": "float32"},
    chunksize=2_000_000)])
d_all = d_all.groupby(["year", "uf", "sex", "age_group", "cause"], as_index=False, dropna=False)["deaths"].sum()
mc_all = by_state(src.read(sm.input.multiple, cfg, dtype={"mun": str, "sex": int, "age_group": "float"}),
                  ["sex", "age_group", "outcome"], "deaths")
pop = pd.concat([by_state(c, ["sex", "age_group"], "population") for c in pd.read_csv(
    sm.input.population, sep="\t", dtype={"mun": str}, chunksize=2_000_000)])
pop = pop.groupby(["year", "uf", "sex", "age_group"], as_index=False)["population"].sum()
if sorted(pop["year"].unique()) != list(range(y0, y1 + 1)):
    raise ValueError(f"population is missing years of {y0}-{y1}")
if set(std["age_group"]) != set(pop["age_group"]):
    raise ValueError("standard and population age groups differ")


def expand(df, value):
    """Rows for Brazil and each region, sex 'all' plus men and women (sex 1 = male, 2 = female)."""
    df = df.assign(region=df["uf"].map(regions))
    parts = []
    for area in ("Brazil", "region"):
        a = df.assign(area="Brazil" if area == "Brazil" else df["region"])
        parts.append(a.assign(sex_out="all"))
        parts.append(a[a["sex"].isin([1, 2])].assign(sex_out=a["sex"].map({1: "male", 2: "female"})))
    out = pd.concat(parts, ignore_index=True)
    return (out.groupby(["year", "area", "sex_out", "age_group"], as_index=False)[value].sum()
            .rename(columns={"sex_out": "sex"}))


popg = expand(pop, "population")
series = {name: dict(label=o["label"], kind="outcome", source=o.get("source", "underlying"),
                     codes=",".join(o["codes"]) if "codes" in o else ",".join(o["any"]) + (
                         f"; excluding any {','.join(o['exclude_any'])}" if o.get("exclude_any") else ""))
          for name, o in cfg["definitions"].items()}
series.update({name: dict(label=r["label"], kind="reference", source="underlying",
                          codes=",".join(p + "*" for p in r["prefixes"]) if any(r["prefixes"]) else "all")
               for name, r in acfg["reference"].items()})

rows, excluded = [], []
for name, meta in series.items():
    if meta["kind"] == "reference":
        x = d_all[d_all["cause"].str.startswith(tuple(acfg["reference"][name]["prefixes"]))]
    elif meta["source"] == "underlying":
        x = d_all[d_all["cause"].isin(cfg["definitions"][name]["codes"])]
    elif meta["source"] == "any_mention":
        x = mc_all[mc_all["outcome"] == name]
    else:
        raise ValueError(f"{name}: unknown source {meta['source']}")
    bad_state = x["uf"].map(regions).isna()
    no_age = x["age_group"].isna()
    excluded.append(pd.DataFrame({
        "series": name, "year": range(y0, y1 + 1),
        "deaths_total": x.groupby("year")["deaths"].sum().reindex(range(y0, y1 + 1), fill_value=0).values,
        "unknown_state": x[bad_state].groupby("year")["deaths"].sum().reindex(range(y0, y1 + 1), fill_value=0).values,
        "unknown_age": x[~bad_state & no_age].groupby("year")["deaths"].sum().reindex(range(y0, y1 + 1),
                                                                                       fill_value=0).values,
        "unknown_sex_kept_in_all": x[~bad_state & ~no_age & (x["sex"] == 0)].groupby("year")["deaths"].sum().reindex(
            range(y0, y1 + 1), fill_value=0).values}))
    ok = x[~bad_state & ~no_age].assign(age_group=lambda t: t["age_group"].astype(int))
    dd = expand(ok, "deaths")
    g = popg.merge(dd, on=["year", "area", "sex", "age_group"], how="left").fillna({"deaths": 0})
    g = g.merge(std, on="age_group")
    g["rate"] = g["deaths"] / g["population"]
    for col in ("w", "w_trunc"):
        g[f"r_{col}"] = g[col] * g["rate"]
        g[f"v_{col}"] = g[col] ** 2 * g["deaths"] / g["population"] ** 2
    s = g.groupby(["year", "area", "sex"], as_index=False).agg(
        deaths=("deaths", "sum"), population=("population", "sum"), asr=("r_w", "sum"), var=("v_w", "sum"),
        asr_trunc=("r_w_trunc", "sum"), var_trunc=("v_w_trunc", "sum"))
    s["crude_rate"] = 1e5 * s["deaths"] / s["population"]
    for a, v in (("asr", "var"), ("asr_trunc", "var_trunc")):
        se = 1e5 * np.sqrt(s[v])
        s[a] = 1e5 * s[a]
        s[f"{a}_lo"] = np.maximum(s[a] - 1.96 * se, 0)
        s[f"{a}_hi"] = s[a] + 1.96 * se
    rows.append(s.drop(columns=["var", "var_trunc"]).assign(series=name, label=meta["label"], kind=meta["kind"],
                                                            source=meta["source"], codes=meta["codes"]))
    b = s[(s["area"] == "Brazil") & (s["sex"] == "all")].set_index("year")
    print(f"{name}: {int(x['deaths'].sum()):,} {UNIT} {y0}-{y1}; Brazil ASR {b.loc[y0, 'asr']:.2f} -> "
          f"{b.loc[y1, 'asr']:.2f}; ASR {trunc}+ {b.loc[y0, 'asr_trunc']:.1f} -> {b.loc[y1, 'asr_trunc']:.1f} per 100k",
          file=sys.stderr)

out = pd.concat(rows, ignore_index=True)
out["deaths"] = out["deaths"].astype(int)
area_order = ["Brazil"] + [r for r in ["North", "Northeast", "Center-West", "Southeast", "South"]]
out["area"] = pd.Categorical(out["area"], area_order, ordered=True)
out["sex"] = pd.Categorical(out["sex"], ["all", "male", "female"], ordered=True)
out["series"] = pd.Categorical(out["series"], list(series), ordered=True)
out = out.sort_values(["series", "area", "sex", "year"])
out = out[["series", "label", "kind", "source", "codes", "area", "sex", "year", "deaths", "population", "crude_rate",
           "asr", "asr_lo", "asr_hi", "asr_trunc", "asr_trunc_lo", "asr_trunc_hi"]]
src.write(out, sm.output.asr, cfg, float_format="%.4f")
src.write(pd.concat(excluded), sm.output.excluded, cfg)
