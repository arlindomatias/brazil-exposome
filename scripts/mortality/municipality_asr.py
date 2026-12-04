"""Age-standardised cancer death rate per municipality (both sexes) for the years in config `map.years`.

Snakemake script. Deaths: SQLite database, municipality of residence = first 6 digits of CODMUNRES (7 digits
until 2005, 6 from 2006; the 7th is a check digit). Population: POPSVS zip of each year, municipality x single
age (80 = 80+), first 6 digits of COD_MUN. Standard and method as in age_standardised_rates.py (direct
method, 5-year groups to 80+, Poisson 95% CI).

Also writes the deaths and population per municipality x 5-year age group (output `ages`), so that
rates of groups of municipalities can be standardised by pooling (asr_by_income.py).

Deaths with unknown age, and deaths whose municipality is not in the population file (codes UF0000 =
municipality unknown), are left out and counted in results/asr_municipality_excluded.tsv.

Empirical Bayes smoothing (config `map.smoothing`; Marshall 1991, method of moments, normal approximation
applied to the directly standardised rate). Prior group = state (UF):
- prior mean m = age-standardised rate of the state (all its municipalities pooled);
- sampling variance of municipality i, computed from the state's age-specific rates lambda_a (so it is
  defined for municipalities without deaths): v_i = sum_a w_a^2 lambda_a / p_ia;
- between-municipality variance of the state: tau2 = max(0, sum_i p_i (ASR_i - m)^2 / sum_i p_i - sum_i p_i v_i / sum_i p_i);
- shrinkage weight W_i = tau2 / (tau2 + v_i); smoothed rate = W_i ASR_i + (1 - W_i) m.
States with a single municipality (Federal District) keep the raw rate (W = 1).
"""
import sqlite3
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.params.popdir)
from popsvs import read_popsvs_zip  # noqa: E402

cfg = sm.config
years = cfg["map"]["years"]
std = pd.read_csv(sm.input.standard, sep="\t")
std["w"] = std["weight"] / std["weight"].sum()

con = sqlite3.connect(f"file:{sm.input.db}?mode=ro", uri=True)
rows, excluded, ages = [], [], []
for year, zpath in zip(years, sm.input.zips):
    p = read_popsvs_zip(zpath)
    if set(p["ANO"].astype(int)) != {year}:
        raise ValueError(f"{zpath} is not year {year}")
    pop = pd.DataFrame({"mun": p["COD_MUN"].str[:6],
                        "age_start": np.minimum(p["IDADE"].astype(int) // 5 * 5, 80),
                        "population": p["POP"].astype(np.int64)})
    pop = pop.groupby(["mun", "age_start"], as_index=False)["population"].sum()
    d = pd.read_sql_query(
        f"""SELECT substr(CODMUNRES, 1, 6) AS mun,
                   CASE WHEN substr(IDADE, 1, 1) IN ('0', '1', '2', '3') AND IDADE <> '' THEN 0
                        WHEN substr(IDADE, 1, 1) = '4' THEN CAST(substr(IDADE, 2, 2) AS INTEGER)
                        WHEN substr(IDADE, 1, 1) = '5' THEN 100 + CAST(substr(IDADE, 2, 2) AS INTEGER)
                        ELSE NULL END AS age, COUNT(*) AS deaths
            FROM {cfg['input']['table']} WHERE ANO = ? GROUP BY mun, age""",
        con, params=(str(year),))
    n_age = int(d.loc[d["age"].isna(), "deaths"].sum())
    d = d[d["age"].notna()].copy()
    known = d["mun"].isin(pop["mun"])
    n_mun = int(d.loc[~known, "deaths"].sum())
    excluded += [dict(year=year, reason="unknown age", deaths=n_age),
                 dict(year=year, reason="municipality not in the population file (unknown municipality)",
                      deaths=n_mun)]
    d = d[known]
    d["age_start"] = np.minimum(d["age"].astype(int) // 5 * 5, 80)
    d = d.groupby(["mun", "age_start"], as_index=False)["deaths"].sum()
    g = pop.merge(d, on=["mun", "age_start"], how="left").fillna({"deaths": 0}).merge(std[["age_start", "w"]])
    g["uf"] = g["mun"].str[:2]
    ages.append(g[["mun", "age_start", "deaths", "population"]].assign(year=year))
    g["wr"] = g["w"] * g["deaths"] / g["population"]
    g["wv"] = g["w"] ** 2 * g["deaths"] / g["population"] ** 2
    s = g.groupby("mun", as_index=False).agg(deaths=("deaths", "sum"), population=("population", "sum"),
                                             asr=("wr", "sum"), var=("wv", "sum"))
    se = 1e5 * np.sqrt(s["var"])
    s["asr"] = 1e5 * s["asr"]
    s["crude_rate"] = 1e5 * s["deaths"] / s["population"]
    s["asr_lo"] = np.maximum(s["asr"] - 1.96 * se, 0)
    s["asr_hi"] = s["asr"] + 1.96 * se
    s.insert(0, "year", year)
    s.insert(2, "uf", s["mun"].str[:2])
    # ---- empirical Bayes smoothing towards the state rate
    st = g.groupby(["uf", "age_start"], as_index=False).agg(d_=("deaths", "sum"), p_=("population", "sum"), w=("w", "first"))
    st["lam"] = st["d_"] / st["p_"]
    prior = (st.assign(wr=st["w"] * st["lam"]).groupby("uf")["wr"].sum() * 1e5).rename("prior_mean")
    gv = g.merge(st[["uf", "age_start", "lam"]], on=["uf", "age_start"])
    v = (gv.assign(v=gv["w"] ** 2 * gv["lam"] / gv["population"]).groupby("mun")["v"].sum() * 1e10).rename("v")
    s = s.merge(prior, left_on="uf", right_index=True).merge(v, left_on="mun", right_index=True)
    def tau2(x):
        if len(x) < 2:
            return np.inf
        pw = x["population"] / x["population"].sum()
        return max(0.0, float((pw * (x["asr"] - x["prior_mean"]) ** 2).sum() - (pw * x["v"]).sum()))
    t2 = s.groupby("uf")[["population", "asr", "prior_mean", "v"]].apply(tau2).rename("tau2")
    s = s.merge(t2, left_on="uf", right_index=True)
    s["eb_weight"] = np.where(np.isinf(s["tau2"]), 1.0, s["tau2"] / (s["tau2"] + s["v"]))
    s["asr_eb"] = s["eb_weight"] * s["asr"] + (1 - s["eb_weight"]) * s["prior_mean"]
    s = s.drop(columns=["v", "tau2"])
    print(f"{year}: tau (SD between municipalities, per state) " +
          ", ".join(f"{u} {np.sqrt(t):.1f}" for u, t in t2.items() if np.isfinite(t)), file=sys.stderr)
    rows.append(s.drop(columns="var"))
    print(f"{year}: {len(s)} municipalities, {int(s['deaths'].sum()):,} deaths; excluded {n_age} unknown age, "
          f"{n_mun} unknown municipality; municipalities with 0 deaths: {(s['deaths'] == 0).sum()}", file=sys.stderr)
con.close()

out = pd.concat(rows, ignore_index=True)
out["deaths"] = out["deaths"].astype(int)
out.to_csv(sm.output.asr, sep="\t", index=False, float_format="%.4f")
pd.DataFrame(excluded).to_csv(sm.output.excluded, sep="\t", index=False)
ages = pd.concat(ages, ignore_index=True)[["year", "mun", "age_start", "deaths", "population"]]
ages["deaths"] = ages["deaths"].astype(int)
ages.to_csv(sm.output.ages, sep="\t", index=False)
