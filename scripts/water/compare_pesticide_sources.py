"""Compare pesticide use on farms (Censo Agro 2017) with the SISAGUA drinking-water indicators (Snakemake script).

SISAGUA counts (data/municipality_sisagua.tsv) are pooled over its years (2020-2024) per municipality. Indicators:
- monitored: 1 if the municipality has any pesticide analysis of treated water (all municipalities);
- among monitored municipalities: naive detection rate (numeric results / analyses), share of numeric results equal
  to the LD/LQ (limit typed as a result), share in samples with many "quantified" pesticides, cleaned detection rate
  (numeric, not at the limit, not in such samples / analyses), any result above the VMP (0/1), analyses per year;
- nitrate: median of the yearly municipal medians (mg/L N), share of analyses above the limit.
Each indicator is compared with the share of farm establishments that used pesticides and with their density
(results/layer_pesticides.tsv, census year 2022 = Censo Agro 2017): Spearman correlation, for Brazil and each
region (region = first digit of the municipality code, data/uf_regions.tsv).

Output results/pesticide_sources_comparison.tsv: indicator, scope, municipalities, median of the indicator, Spearman
with the pesticide share and with the density.
"""
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")

s = pd.read_csv(sm.input.sisagua, sep="\t", dtype={"mun": str})
years = s["year"].nunique()
nitrate_median = s.groupby("mun")["nitrate_median"].median()
p = s.drop(columns=["year", "nitrate_median"]).groupby("mun").sum()
agro = pd.read_csv(sm.input.pesticides, sep="\t", dtype={"mun": str})
agro = agro[agro["year"] == 2022].set_index("mun")[["pesticide_establishments", "pesticide_establishment_density"]]
regions = pd.read_csv(sm.input.uf_regions, sep="\t", dtype=str).set_index("uf")["region"]
extra = sorted(set(p.index) - set(agro.index))
print(f"SISAGUA codes not in the mesh (dropped): {extra}", file=sys.stderr)

d = agro.copy()
p = p.reindex(d.index)
an = p["pesticide_analyses"]
d["monitored"] = (an > 0).astype(float)
mon = an > 0
d["analyses_per_year"] = (an / years).where(mon)
d["naive_detection_rate"] = (p["pesticide_numeric"] / an).where(mon)
num = p["pesticide_numeric"]
d["share_numeric_at_limit"] = (p["pesticide_at_limit"] / num).where(num > 0)
d["share_numeric_many"] = (p["pesticide_many"] / num).where(num > 0)
d["clean_detection_rate"] = (p["pesticide_clean"] / an).where(mon)
d["any_above_vmp"] = (p["pesticide_above_vmp"] > 0).astype(float).where(mon)
d["nitrate_median"] = nitrate_median.reindex(d.index)
na = p["nitrate_analyses"]
d["nitrate_above_limit_share"] = (p["nitrate_above_limit"] / na).where(na > 0)
d["region"] = d.index.str[:2].map(regions)

indicators = ["monitored", "analyses_per_year", "naive_detection_rate", "share_numeric_at_limit",
              "share_numeric_many", "clean_detection_rate", "any_above_vmp", "nitrate_median",
              "nitrate_above_limit_share"]
rows = []
for scope, g in [("Brazil", d)] + list(d.groupby("region")):
    for ind in indicators:
        x = g[[ind, "pesticide_establishments", "pesticide_establishment_density"]].dropna()
        rows.append(dict(indicator=ind, scope=scope, municipalities=len(x), median=x[ind].median(),
                         mean=x[ind].mean(),
                         spearman_pesticide_share=x[ind].corr(x["pesticide_establishments"], method="spearman"),
                         spearman_pesticide_density=x[ind].corr(x["pesticide_establishment_density"],
                                                                method="spearman")))
out = pd.DataFrame(rows)
out.to_csv(sm.output[0], sep="\t", index=False, float_format="%.4g")
with pd.option_context("display.width", 200, "display.max_columns", 20, "display.max_rows", 200):
    print(out.to_string(index=False), file=sys.stderr)
