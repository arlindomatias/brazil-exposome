"""Design table of the regional outcome ExWAS (Snakemake script; read by scripts/outcomes/exwas_outcomes_region.R).

For each exposome year of config `outcomes.exwas.exposome_years`: the mapped variables with coverage >= `min_coverage`
(as scripts/outcomes/exwas_outcomes.py), log1p when |skewness| > `skew_log` and min >= 0, then z-scored over all
municipalities with a value (NATIONAL scale). Also national z-scores of every adjuster column of
data/outcome_adjusters.tsv (ill_defined_pct, age structure) and of the health-care access adjusters of config
`outcomes.region.access` in `access_year` (same transform rule). Missing values stay missing.

Outputs: data/outcome_region/design.tsv (year, mun, region, adj_<column>, acc_<variable>, x_<exposure>) and
data/outcome_region/exposures.tsv (year, exposure, transform, n).
"""
import sys

import numpy as np
import pandas as pd
from scipy.stats import skew

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, f"{sm.scriptdir}/../exposome")
from map_variables import map_variables  # noqa: E402

ecfg, rcfg = sm.config["outcomes"]["exwas"], sm.config["outcomes"]["region"]
coords = pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str})
regions = pd.read_csv(sm.input.regions, sep="\t", dtype={"uf": str}).set_index("uf")["region"]
muns = pd.Index(coords["mun"])
long = pd.read_csv(sm.input.exposome, sep="\t", dtype={"mun": str})
adj = pd.read_csv(sm.input.adjusters, sep="\t", dtype={"mun": str}).set_index("mun").reindex(muns)
mapped, _, _ = map_variables(sm.config)


def zscore(x):
    x = x.astype(float)
    t = "z"
    ok = x.dropna()
    if abs(skew(ok)) > float(ecfg["skew_log"]) and ok.min() >= 0:
        x, t = np.log1p(x), "log1p, z"
    return (x - x.mean()) / x.std(), t


base = pd.DataFrame(index=muns)
base["region"] = muns.str[:2].map(regions)
for c in [c for c in adj.columns if c.endswith("_pct")]:
    base[f"adj_{c}"] = (adj[c] - adj[c].mean()) / adj[c].std()
acc_year = long[long["year"] == int(rcfg["access_year"])].pivot(index="mun", columns="variable", values="value")
for v in rcfg["access"]:
    base[f"acc_{v}"], t = zscore(acc_year[v].reindex(muns))
    print(f"access adjuster {v} {rcfg['access_year']}: {t}", file=sys.stderr)

frames, meta = [], []
for year in [int(y) for y in ecfg["exposome_years"]]:
    wide = long[long["year"] == year].pivot(index="mun", columns="variable", values="value").reindex(muns)
    cover = wide.notna().mean()
    exposures = [v for v in mapped if v in wide.columns and cover[v] >= float(ecfg["min_coverage"])]
    d = base.copy()
    for v in exposures:
        d[f"x_{v}"], t = zscore(wide[v])
        meta.append({"year": year, "exposure": v, "transform": t, "n": int(wide[v].notna().sum())})
    d.insert(0, "year", year)
    frames.append(d.reset_index().rename(columns={"index": "mun"}))
    print(f"{year}: {len(exposures)} exposures", file=sys.stderr)
out = pd.concat(frames)
out.to_csv(sm.output.design, sep="\t", index=False, float_format="%.6g")
pd.DataFrame(meta).to_csv(sm.output.exposures, sep="\t", index=False)
