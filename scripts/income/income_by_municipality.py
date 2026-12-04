"""Municipal mean household income per capita, one table for all census years (Snakemake script).

Reads the JSON files written by download_income.py (same order as config `income.sources`) and writes
data/income_municipality.tsv: year, mun (first 6 digits of the IBGE code), income_mean (mean monthly
household income per capita), income_median (2022 only; empty for the Atlas), source. Two formats:
- Ipeadata OData (`value`: SERCODIGO, VALDATA, VALVALOR, NIVNOME, TERCODIGO); rows of level "Municípios"
  and the census year are kept;
- IBGE SIDRA v3 (list of variables, each with resultados[0].series[].localidade.id / serie[year]);
  variable 13431 = mean, 13534 = median.
Fails if a municipality code is repeated within a year.
"""
import json
import sys

import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sources = sm.config["income"]["sources"]
SIDRA_VAR = {"13431": "income_mean", "13534": "income_median"}

tables = []
for year, path in zip(sources, sm.input):
    d = json.load(open(path))
    if isinstance(d, dict) and "value" in d:          # Ipeadata OData
        v = pd.DataFrame(d["value"])
        v = v[(v["NIVNOME"] == "Municípios") & (v["VALDATA"].str[:4] == str(year))]
        t = pd.DataFrame({"mun": v["TERCODIGO"].astype(str).str[:6], "income_mean": v["VALVALOR"].astype(float)})
        t["income_median"] = float("nan")
    else:                                              # IBGE SIDRA v3
        cols = {}
        for var in d:
            s = var["resultados"][0]["series"]
            cols[SIDRA_VAR[var["id"]]] = pd.Series({x["localidade"]["id"][:6]: float(x["serie"][str(year)])
                                                    for x in s})
        t = pd.DataFrame(cols).rename_axis("mun").reset_index()
    if t["mun"].duplicated().any():
        raise ValueError(f"{path}: repeated municipality codes")
    t.insert(0, "year", int(year))
    t["source"] = sources[year]["label"]
    tables.append(t[["year", "mun", "income_mean", "income_median", "source"]])
    print(f"{year}: {len(t)} municipalities, mean income per capita median {t['income_mean'].median():.0f} "
          f"(range {t['income_mean'].min():.0f}-{t['income_mean'].max():.0f})", file=sys.stderr)

out = pd.concat(tables, ignore_index=True).sort_values(["year", "mun"])
out.to_csv(sm.output[0], sep="\t", index=False, float_format="%.2f")
