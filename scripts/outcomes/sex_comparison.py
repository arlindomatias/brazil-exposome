"""Sex-stratified comparison of the outcomes (Snakemake script).

1. ExWAS heterogeneity: the change and trend ExWAS fitted within men and within women (rule exwas_outcomes_change_sex,
   expected deaths from the national rates of each sex) are merged per approach x outcome x exposome year x exposure;
   ratio of the RR women / men and z test of the difference of the log RR (SE from the 95% CI, the two sexes treated as
   independent samples), Benjamini-Hochberg within approach x outcome x exposome year (converged models only).
2. SMR by region and sex per period (from the sex-specific summaries) and Spearman correlation of the municipal
   empirical-Bayes SMR of men and women (all municipalities, and those with expected >= 5 deaths in both sexes).
3. Female / male ratio of the yearly age-standardised rates (results/<group>/asr_by_year.tsv), Brazil and regions,
   Segi ASR and the 60+ truncated ASR, with a log-normal 95% CI.
Source (params.source, scripts/outcomes/source.py): deaths, or SUS admissions (SAR; files admissions_*).
"""
import sys

import numpy as np
import pandas as pd
from scipy.stats import norm, spearmanr
from statsmodels.stats.multitest import multipletests

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.scriptdir)
import source as src  # noqa: E402

cfg = src.load(sm)
alpha = float(cfg["exwas"]["alpha"])

# 1. ExWAS heterogeneity between sexes
keys = ["approach", "baseline", "outcome", "exposome_year", "exposure", "label", "group"]
ex = {}
for sex in ("male", "female"):
    t = pd.read_csv(getattr(sm.input, f"exwas_{sex}"), sep="\t")
    t = t[t["converged"]]
    t["log_rr"] = np.log(t["rr"])
    t["se"] = (np.log(t["rr_hi"]) - np.log(t["rr_lo"])) / (2 * norm.ppf(0.975))
    ex[sex] = t[keys + ["n", "cases", "rr", "rr_lo", "rr_hi", "q_bh", "marked", "log_rr", "se"]]
h = ex["male"].merge(ex["female"], on=keys, suffixes=("_male", "_female"))
h["ratio_female_male"] = np.exp(h["log_rr_female"] - h["log_rr_male"])
z = (h["log_rr_female"] - h["log_rr_male"]) / np.sqrt(h["se_male"] ** 2 + h["se_female"] ** 2)
h["p_het"] = 2 * norm.sf(np.abs(z))
h["q_het"] = np.nan
for _, idx in h.groupby(["approach", "baseline", "outcome", "exposome_year"]).groups.items():
    h.loc[idx, "q_het"] = multipletests(h.loc[idx, "p_het"], method="fdr_bh")[1]
h["heterogeneous"] = h["q_het"] < alpha
h = h.drop(columns=["log_rr_male", "log_rr_female", "se_male", "se_female"])
h.to_csv(sm.output.exwas, sep="\t", index=False, float_format="%.5g")
for (ap, out, yr), g in h.groupby(["approach", "outcome", "exposome_year"], sort=False):
    het = g[g["heterogeneous"]]
    print(f"{ap} / {out} / {yr}: {len(g)} exposures; Spearman(log RR men, women) "
          f"{spearmanr(np.log(g['rr_male']), np.log(g['rr_female']))[0]:.2f}; heterogeneous (q < {alpha}): "
          + (", ".join(f"{r.exposure} men {r.rr_male:.2f} women {r.rr_female:.2f}" for r in het.itertuples())
             or "none"), file=sys.stderr)

# 2. SMR by region and sex; municipal correlation of the EB SMR between sexes
rows = []
for sex in ("male", "female"):
    s = src.read(getattr(sm.input, f"summary_{sex}"), cfg)
    reg = s.melt(id_vars=["period", "outcome"], value_vars=[c for c in s.columns if c.startswith("smr_")
                                                            and c[4:] in ("north", "northeast", "center_west",
                                                                          "southeast", "south")],
                 var_name="region", value_name="smr")
    reg["region"] = reg["region"].str[4:].map({"north": "North", "northeast": "Northeast", "center_west": "Center-West",
                                               "southeast": "Southeast", "south": "South"})
    rows.append(reg.assign(sex=sex))
reg = pd.concat(rows).pivot_table(index=["period", "outcome", "region"], columns="sex", values="smr").reset_index()
oe = {sex: src.read(getattr(sm.input, f"oe_{sex}"), cfg, dtype={"mun": str}) for sex in ("male", "female")}
m = oe["male"].merge(oe["female"], on=["period", "outcome", "mun"], suffixes=("_male", "_female"))
cor = []
for (period, outcome), g in m.groupby(["period", "outcome"], sort=False):
    big = g[(g["expected_male"] >= 5) & (g["expected_female"] >= 5)]
    cor.append(dict(period=period, outcome=outcome, rho_eb_all=spearmanr(g["smr_eb_male"], g["smr_eb_female"])[0],
                    n_all=len(g), rho_eb_e5=spearmanr(big["smr_eb_male"], big["smr_eb_female"])[0] if len(big) > 10
                    else np.nan, n_e5=len(big)))
cor = pd.DataFrame(cor)
smr = reg.merge(cor, on=["period", "outcome"], how="left").rename(columns={"male": "smr_male", "female": "smr_female"})
src.write(smr, sm.output.smr, cfg, float_format="%.4g")
print(cor.to_string(index=False, float_format=lambda v: f"{v:.2f}"), file=sys.stderr)

# 3. Female / male ratio of the yearly ASR
a = src.read(sm.input.asr, cfg)
a = a[a["kind"] == "outcome"]
out = []
for col in ("asr", "asr_trunc"):
    w = a.pivot_table(index=["series", "label", "area", "year"], columns="sex", values=[col, f"{col}_hi"])
    se_f = (w[(f"{col}_hi", "female")] - w[(col, "female")]) / 1.96
    se_m = (w[(f"{col}_hi", "male")] - w[(col, "male")]) / 1.96
    ratio = w[(col, "female")] / w[(col, "male")]
    se = np.sqrt((se_f / w[(col, "female")]) ** 2 + (se_m / w[(col, "male")]) ** 2)
    out.append(pd.DataFrame({"rate": col, "ratio_female_male": ratio, "lo": ratio * np.exp(-1.96 * se),
                             "hi": ratio * np.exp(1.96 * se)}).reset_index())
asr = pd.concat(out)
asr.to_csv(sm.output.asr_ratio, sep="\t", index=False, float_format="%.4f")
b = asr[(asr["area"] == "Brazil") & (asr["rate"] == "asr")].pivot(index="year", columns="series",
                                                                    values="ratio_female_male")
print("female / male ASR ratio, Brazil:\n" + b.iloc[sorted({0, len(b) // 2, len(b) - 1})].round(2).to_string(),
      file=sys.stderr)
