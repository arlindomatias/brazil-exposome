"""Death-certificate indicators of cancer deaths per municipality of residence (Snakemake script).

SQLite database (read-only), deaths of the years in config `exposome.certificate_years` (first, last), pooled.
Municipality = first 6 digits of CODMUNRES (7 digits until 2005, 6 after). Indicators:
- hospital_deaths: % of cancer deaths that occurred in a hospital (LOCOCOR = 1), a proxy of access to care;
- unspecified_site: % of cancer deaths whose underlying cause is a malignant neoplasm of ill-defined,
  secondary or unspecified site (C76-C80), a proxy of diagnostic quality.
Deaths with an unknown place of death count in the denominator of hospital_deaths.

Output: data/municipality_certificate_indicators.tsv (mun, deaths, hospital_deaths, unspecified_site).
"""
import sqlite3
import sys

import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
first, last = [int(y) for y in sm.config["exposome"]["certificate_years"]]

con = sqlite3.connect(f"file:{sm.input.db}?mode=ro", uri=True)
d = pd.read_sql_query(
    f"""SELECT substr(CODMUNRES, 1, 6) AS mun, COUNT(*) AS deaths,
               SUM(LOCOCOR = '1') AS hospital,
               SUM(substr(CAUSABAS, 1, 3) BETWEEN 'C76' AND 'C80') AS unspecified
        FROM {sm.config['input']['table']}
        WHERE CAST(ANO AS INTEGER) BETWEEN {first} AND {last}
        GROUP BY mun""", con)
con.close()
bad = d[~d["mun"].str.fullmatch(r"\d{6}") | d["mun"].str.endswith("0000")]
d = d.drop(bad.index)
d["hospital_deaths"] = 100 * d["hospital"] / d["deaths"]
d["unspecified_site"] = 100 * d["unspecified"] / d["deaths"]
d[["mun", "deaths", "hospital_deaths", "unspecified_site"]].to_csv(sm.output[0], sep="\t", index=False,
                                                                     float_format="%.3f")
print(f"{first}-{last}: {len(d)} municipalities, {int(d['deaths'].sum()):,} deaths; "
      f"{int(bad['deaths'].sum())} deaths with an unknown or state-level municipality code left out "
      f"({sorted(bad['mun'])[:10]})", file=sys.stderr)
