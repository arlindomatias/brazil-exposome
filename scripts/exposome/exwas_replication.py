"""Replication of the spatial ExWAS across the five regions (Snakemake script; analysis 2 adapted from Patel et al.,
Nat Med 2026, where each NHANES wave is a replication sample).

Inputs: data/bym2_region/*.tsv (one BYM2 model per region x site x exposure, RR per NATIONAL SD), results/exwas_bym2.tsv
(national BYM2 and NB estimates). Per site x exposure:
- `regions_same_direction`: regions whose 95% credible interval excludes 1 on the side of the national estimate;
  `regions_opposite`: excludes 1 on the other side; `replicated` = same direction in >= `replication.min_regions`
  regions (config) and none opposite;
- random-effects meta-analysis of the regional log RRs (DerSimonian-Laird, SE = posterior SD): pooled RR + 95% CI,
  tau, I^2, Cochran's Q p value;
- national flags: `national_signal` (national CrI excludes 1) and `national_marked` (also |log RR| >= log mark_min_rr).
Replication rate (paper's definition adapted) = share of national signals replicated, reported by national status.
Outputs: results/exwas_region.tsv (all regional rows with label/domain), results/exwas_replication.tsv.
"""
import sys

import numpy as np
import pandas as pd
from scipy.stats import chi2, norm

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
k_min = int(sm.config["replication"]["min_regions"])
m_rr = float(sm.config["exwas"]["mark_min_rr"])
reg = pd.concat([pd.read_csv(f, sep="\t") for f in sm.input.regions], ignore_index=True)
nat = pd.read_csv(sm.input.national, sep="\t")
var = pd.read_csv(sm.input.variables, sep="\t").set_index("variable")
reg["label"] = reg["exposure"].map(var["label"])
reg["domain"] = reg["exposure"].map(var["domain"])
reg.to_csv(sm.output.regions, sep="\t", index=False, float_format="%.5g")

e = reg[(reg["exposure"] != ".null") & reg["rr"].notna()].copy()
e["b"], e["se"] = np.log(e["rr"]), e["log_rr_sd"]
nat = nat[nat["exposure"] != ".null"].set_index(["site", "exposure"])
rows = []
for (site, exp_), g in e.groupby(["site", "exposure"], sort=False):
    n_ = nat.loc[(site, exp_)]
    sign = np.sign(np.log(n_["rr"]))
    up, down = g["rr_lo"] > 1, g["rr_hi"] < 1
    same = int((up if sign > 0 else down).sum())
    opp = int((down if sign > 0 else up).sum())
    w = 1 / g["se"] ** 2
    b_fe = (w * g["b"]).sum() / w.sum()
    q = (w * (g["b"] - b_fe) ** 2).sum()
    k = len(g)
    tau2 = max(0.0, (q - (k - 1)) / (w.sum() - (w ** 2).sum() / w.sum())) if k > 1 else 0.0
    wr = 1 / (g["se"] ** 2 + tau2)
    b_re, se_re = (wr * g["b"]).sum() / wr.sum(), np.sqrt(1 / wr.sum())
    rows.append(dict(site=site, exposure=exp_, label=var.loc[exp_, "label"], domain=var.loc[exp_, "domain"],
                     regions=k, national_rr=n_["rr"], national_lo=n_["rr_lo"], national_hi=n_["rr_hi"],
                     national_signal=bool(n_["rr_lo"] > 1 or n_["rr_hi"] < 1),
                     national_marked=bool(n_["marked"]), regions_same_direction=same, regions_opposite=opp,
                     replicated=same >= k_min and opp == 0,
                     pooled_rr=np.exp(b_re), pooled_lo=np.exp(b_re - 1.96 * se_re), pooled_hi=np.exp(b_re + 1.96 * se_re),
                     tau=np.sqrt(tau2), i2=max(0.0, (q - (k - 1)) / q) if q > 0 else 0.0,
                     q_p=chi2.sf(q, k - 1) if k > 1 else np.nan,
                     min_regional_rr=g["rr"].min(), max_regional_rr=g["rr"].max()))
out = pd.DataFrame(rows)
out.to_csv(sm.output.replication, sep="\t", index=False, float_format="%.5g")

for name, sel in [("national marked", out["national_marked"]), ("national signal, not marked",
                  out["national_signal"] & ~out["national_marked"]), ("no national signal", ~out["national_signal"])]:
    g = out[sel]
    print(f"{name}: {len(g)} pairs, replicated {g['replicated'].mean():.0%}, median I2 {g['i2'].median():.0%}, "
          f"any opposite region {(g['regions_opposite'] > 0).mean():.0%}", file=sys.stderr)
print(out.loc[out["national_marked"], ["site", "exposure", "national_rr", "regions_same_direction",
      "regions_opposite", "pooled_rr", "i2"]].round(2).to_string(index=False), file=sys.stderr)
