"""SUS cancer cases (Painel-Oncologia) against cancer deaths (SIM), and time to first treatment.

Snakemake script. Years: config `painel.first_year`-`painel.last_year` (complete years). Areas: Brazil and
its five regions (region of residence).

1. Age-standardised rate of SUS-diagnosed cases (direct method, the same Segi-Doll standard and
   population as the death ASR): cases from data/painel_cases.tsv, sites from config `asr.sites`;
   "All cancers" = all C codes except C44 (non-melanoma skin). Sex as in the death ASR (single-sex sites
   for one sex, the rest both sexes). Compared with the death ASR from results/asr_by_year.tsv (which
   includes the few C44 deaths, < 1%): mortality-to-case ratio = death ASR / case ASR, per year and for
   the mean of the period. The Painel counts only cases diagnosed by pathology or treated in the SUS while
   the SIM counts every death, so the ratio is not the mortality-to-incidence ratio of a population
   registry: it is high where few cases reach the Painel (private care, no pathology, poor recording).
2. Time from pathology report to first treatment (malignant cases, Law 12.732/2012 limit of 60 days):
   per year and area, and per site for the period: share with no treatment recorded and, among the
   treated, share within 30 and 60 days (treatment before the report counts as 0-30 days, as in the
   Painel, unless more than 90 days before).
3. Stage at first chemotherapy or radiotherapy (surgery carries no stage): share of stage III-IV among
   staged cases (0-IV), per site and area, for the period.

Writes results/painel_asr.tsv, results/painel_time_to_treatment_summary.tsv and results/painel_stage.tsv.
"""
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config
first, last = cfg["painel"]["first_year"], cfg["painel"]["last_year"]
sites = cfg["asr"]["sites"]
sex_only = cfg["asr"].get("sex_only", {})
period = f"{first}–{last}"

ufs = pd.read_csv(sm.input.ufs, sep="\t", dtype=str)
std = pd.read_csv(sm.input.standard, sep="\t")
std["w"] = std["weight"] / std["weight"].sum()


def areas(df):
    """Duplicate rows for Brazil + each region (column `area`)."""
    return pd.concat([df.assign(area="Brazil"), df.assign(area=df["region"])], ignore_index=True)


def site_rows(df, codes):
    if codes == "ALL":
        return df[df["code"].str.startswith("C") & (df["code"] != "C44")]
    return df[df["code"].isin(codes)]


def sexes(label):
    return [sex_only[label]] if label in sex_only else ["all"]


# 1. Case ASR and mortality-to-case ratio
cases = pd.read_csv(sm.input.cases, sep="\t")
cases = areas(cases[cases["year"].between(first, last)])
pop = pd.read_csv(sm.input.population, sep="\t", dtype={"uf": str}).merge(ufs[["uf", "region"]], on="uf")
pop = pop[pop["year"].between(first, last)]
missing = set(range(first, last + 1)) - set(pop["year"])
if missing:
    raise ValueError(f"No population for {sorted(missing)}; lower painel.last_year")
pop["age_start"] = np.minimum(pop["age"] // 5 * 5, 80)
pop = areas(pop).groupby(["year", "area", "sex", "age_start"], as_index=False)["population"].sum()
dasr = pd.read_csv(sm.input.asr, sep="\t")

rows = []
for label, codes in sites.items():
    sel = site_rows(cases, codes)
    for sex in sexes(label):
        s = sel if sex == "all" else sel[sel["sex"] == sex]
        p = pop if sex == "all" else pop[pop["sex"] == sex]
        c = s.groupby(["year", "area", "age_start"])["cases"].sum()
        p = p.groupby(["year", "area", "age_start"])["population"].sum()
        t = pd.concat([c, p], axis=1).fillna({"cases": 0}).reset_index().merge(std[["age_start", "w"]], on="age_start")
        t["r"] = t["w"] * t["cases"] / t["population"]
        a = t.groupby(["year", "area"]).agg(cases=("cases", "sum"), case_asr=("r", "sum")).reset_index()
        a["case_asr"] *= 1e5
        d = dasr[(dasr["site"] == label) & (dasr["sex"] == sex)][["year", "area", "deaths", "asr"]]
        a = a.merge(d.rename(columns={"asr": "death_asr"}), on=["year", "area"], how="left")
        if a["death_asr"].isna().any():
            raise ValueError(f"{label} {sex}: death ASR missing for some year x area")
        a = a.assign(site=label, sex=sex, period=a["year"].astype(str))
        m = a.groupby("area", as_index=False).agg(cases=("cases", "sum"), deaths=("deaths", "sum"),
                                                  case_asr=("case_asr", "mean"), death_asr=("death_asr", "mean"))
        rows += [a, m.assign(site=label, sex=sex, period=period, year=np.nan)]
asr = pd.concat(rows, ignore_index=True)
asr["mortality_case_ratio"] = asr["death_asr"] / asr["case_asr"]
asr["cases"], asr["deaths"] = asr["cases"].astype(int), asr["deaths"].astype(int)
asr[["site", "sex", "area", "period", "cases", "deaths", "case_asr", "death_asr", "mortality_case_ratio"]].to_csv(
    sm.output.asr, sep="\t", index=False, float_format="%.4f")

# 2. Time to first treatment
delay = pd.read_csv(sm.input.delay, sep="\t")
delay = areas(delay[delay["year"].between(first, last)])


def delay_summary(g):
    n = g["cases"].sum()
    by = g.groupby("days")["cases"].sum()
    untreated = by.get("no treatment recorded", 0)
    treated = n - untreated
    w30 = by.get("0-30", 0)
    w60 = w30 + by.get("31-60", 0)
    return pd.Series(dict(cases=n, treated=treated, pct_no_treatment=100 * untreated / n,
                          pct_within_30=100 * w30 / treated, pct_within_60=100 * w60 / treated,
                          pct_over_180=100 * by.get("> 180", 0) / treated))


out = []
yearly = delay.groupby(["year", "area"]).apply(delay_summary, include_groups=False).reset_index()
out.append(yearly.assign(site="All cancers", period=yearly["year"].astype(str)))
for label, codes in sites.items():
    if codes == "ALL":
        sel = delay
    else:
        sel = delay[delay["code"].isin(codes)]
    s = sel.groupby("area").apply(delay_summary, include_groups=False).reset_index()
    out.append(s.assign(site=label, period=period))
tt = pd.concat(out, ignore_index=True)
tt[["cases", "treated"]] = tt[["cases", "treated"]].astype(int)
tt[["site", "area", "period", "cases", "treated", "pct_no_treatment", "pct_within_30", "pct_within_60",
    "pct_over_180"]].to_csv(sm.output.delay_summary, sep="\t", index=False, float_format="%.2f")

# 3. Stage at first chemotherapy / radiotherapy
st = pd.read_csv(sm.input.treatment, sep="\t")
st = areas(st[st["year"].between(first, last) & st["stage"].isin(["0", "I", "II", "III", "IV"])])
srows = []
for label, codes in sites.items():
    sel = st if codes == "ALL" else st[st["code"].isin(codes)]
    g = sel.groupby(["area", "stage"])["cases"].sum().unstack(fill_value=0)
    g = g.reindex(columns=["0", "I", "II", "III", "IV"], fill_value=0)
    n = g.sum(axis=1)
    srows.append(pd.DataFrame({"site": label, "area": g.index, "period": period, "staged": n.to_numpy(),
                               "pct_stage_0_I": (100 * (g["0"] + g["I"]) / n).to_numpy(),
                               "pct_stage_II": (100 * g["II"] / n).to_numpy(),
                               "pct_stage_III": (100 * g["III"] / n).to_numpy(),
                               "pct_stage_IV": (100 * g["IV"] / n).to_numpy(),
                               "pct_stage_III_IV": (100 * (g["III"] + g["IV"]) / n).to_numpy()}))
pd.concat(srows, ignore_index=True).to_csv(sm.output.stage, sep="\t", index=False, float_format="%.2f")
b = asr[(asr["site"] == "All cancers") & (asr["period"] == period) & (asr["area"] == "Brazil")].iloc[0]
print(f"{period}: Brazil all cancers case ASR {b['case_asr']:.1f}, death ASR {b['death_asr']:.1f}", file=sys.stderr)
