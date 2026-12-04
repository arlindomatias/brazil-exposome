"""Standardised mortality ratio (SMR) per municipality and cancer site, raw and empirically smoothed (Snakemake script).

Input data/municipality_site_observed_expected.tsv (observed O and expected E deaths over config `exwas.years`;
E from national sex x age rates of the same period, indirect standardisation, so SMR = 1 is the national level).
- smr = O / E; exact Poisson 95% CI (chi-square limits); `excess` = CI entirely above 1, `deficit` = entirely below.
- smr_eb: Poisson-gamma empirical Bayes (Clayton & Kaldor 1987; Marshall 1991 method of moments) with ONE national
  prior per site (mean m = sum O / sum E, between-municipality variance A = weighted variance of the SMRs minus
  m / mean E, floored at 0). Weight W = A / (A + m / E): municipalities with few expected deaths are pulled towards
  m. A national prior is used on purpose (a state prior drew state borders on the ASR maps).

Outputs results/smr_municipality.tsv (site, mun, observed, expected, smr, smr_lo, smr_hi, smr_eb, eb_weight,
signal) and results/smr_summary.tsv (per site: municipalities, deaths, median E, share of municipalities with
E < 5, prior mean and SD, P5/P95 of raw and smoothed SMR, municipalities with significant excess/deficit).
"""
import sys

import numpy as np
import pandas as pd
from scipy.stats import chi2

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
d = pd.read_csv(sm.input[0], sep="\t", dtype={"mun": str})
sites = list(sm.config["asr"]["sites"])
if set(d["site"]) != set(sites):
    raise ValueError(f"sites differ from asr.sites: {set(d['site']) ^ set(sites)}")

out, summ = [], []
for site in sites:
    g = d[d["site"] == site].copy()
    O, E = g["observed"].to_numpy(), g["expected"].to_numpy()
    g["smr"] = O / E
    g["smr_lo"] = np.where(O > 0, chi2.ppf(0.025, 2 * O) / 2, 0) / E
    g["smr_hi"] = chi2.ppf(0.975, 2 * (O + 1)) / 2 / E
    m = O.sum() / E.sum()
    s2 = (E * (g["smr"] - m) ** 2).sum() / E.sum()
    A = max(s2 - m / E.mean(), 0.0)
    w = A / (A + m / E)
    g["smr_eb"] = m + w * (g["smr"] - m)
    g["eb_weight"] = w
    g["signal"] = np.select([g["smr_lo"] > 1, g["smr_hi"] < 1], ["excess", "deficit"], "none")
    out.append(g[["site", "mun", "observed", "expected", "smr", "smr_lo", "smr_hi", "smr_eb", "eb_weight", "signal"]])
    summ.append(dict(site=site, municipalities=len(g), deaths=int(O.sum()), median_expected=np.median(E),
                     share_expected_below_5=(E < 5).mean(), prior_mean=m, prior_sd=np.sqrt(A),
                     median_eb_weight=np.median(w),
                     smr_p5=g["smr"].quantile(0.05), smr_p95=g["smr"].quantile(0.95),
                     smr_eb_p5=g["smr_eb"].quantile(0.05), smr_eb_p95=g["smr_eb"].quantile(0.95),
                     excess=int((g["signal"] == "excess").sum()), deficit=int((g["signal"] == "deficit").sum())))
    print(f"{site}: prior SD {np.sqrt(A):.3f}, median W {np.median(w):.2f}, raw P5-P95 "
          f"{summ[-1]['smr_p5']:.2f}-{summ[-1]['smr_p95']:.2f}, EB {summ[-1]['smr_eb_p5']:.2f}-"
          f"{summ[-1]['smr_eb_p95']:.2f}, excess {summ[-1]['excess']}, deficit {summ[-1]['deficit']}", file=sys.stderr)
pd.concat(out).to_csv(sm.output.table, sep="\t", index=False, float_format="%.5g")
pd.DataFrame(summ).to_csv(sm.output.summary, sep="\t", index=False, float_format="%.5g")
