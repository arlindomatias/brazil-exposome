"""Cancer deaths by sex, cancer site and immediate cause of death, for the Sankey diagram (Snakemake script).

SQLite database (read-only), years from config `immediate_cause.first_year` (line A is poorly filled before)
to the last year. Sex from SEXO (1 male, 2 female; other codes unknown, left out and counted). Site = the
3-character ICD-10 category of the underlying cause; the `plots.top_sites` sites with most deaths over the
whole database period (results/deaths_by_year_site.tsv, the same sites and order as the site figure) are kept
and the rest become "Other sites". Immediate cause = first ICD-10 code of line A (LINHAA), grouped with config
`immediate_cause.groups` (first match wins; no match = "Other causes", as in immediate_cause.py); blank line A
is left out and counted.

Outputs: results/sex_site_immediate_cause.tsv (years, sex, site_rank (1 = most deaths, top_sites + 1 = other),
site_code, site, immediate_cause, deaths) and
results/sex_site_immediate_cause_excluded.tsv (reason, deaths).
"""
import sqlite3
import sys

import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config["immediate_cause"]
top_n = int(sm.config["plots"]["top_sites"])

con = sqlite3.connect(f"file:{sm.input.db}?mode=ro", uri=True)
d = pd.read_sql_query(
    f"""SELECT CASE SEXO WHEN '1' THEN 'male' WHEN '2' THEN 'female' ELSE 'unknown' END AS sex,
               substr(CAUSABAS, 1, 3) AS site_code,
               CASE WHEN COALESCE(LINHAA, '') = '' THEN '' ELSE substr(LINHAA, 2, 3) END AS code,
               COUNT(*) AS deaths
        FROM {sm.config['input']['table']}
        WHERE CAST(ANO AS INTEGER) >= {int(cfg['first_year'])}
        GROUP BY sex, site_code, code""", con)
years = pd.read_sql_query(f"SELECT MIN(CAST(ANO AS INTEGER)) AS a, MAX(CAST(ANO AS INTEGER)) AS b "
                          f"FROM {sm.config['input']['table']} WHERE CAST(ANO AS INTEGER) >= {int(cfg['first_year'])}",
                          con).iloc[0]
con.close()

excluded = [dict(reason="unknown sex", deaths=int(d.loc[d["sex"] == "unknown", "deaths"].sum())),
            dict(reason="blank line A (no immediate cause)",
                 deaths=int(d.loc[(d["sex"] != "unknown") & (d["code"] == ""), "deaths"].sum()))]
d = d[(d["sex"] != "unknown") & (d["code"] != "")].copy()


def group_of(code):
    for name, prefixes in cfg["groups"].items():
        if any(code.startswith(p) for p in prefixes):
            return name
    return "Other causes"


codes = pd.Series(d["code"].unique())
d["immediate_cause"] = d["code"].map(dict(zip(codes, codes.map(group_of))))

by_site = pd.read_csv(sm.input.sites, sep="\t")
rank = by_site.groupby(["code", "site"])["deaths"].sum().sort_values(ascending=False).head(top_n).reset_index()
names = dict(zip(rank["code"], rank["site"]))
d["site"] = d["site_code"].map(names).fillna("Other sites")
d["site_rank"] = d["site_code"].map({c: i + 1 for i, c in enumerate(rank["code"])}).fillna(top_n + 1).astype(int)
d.loc[d["site"] == "Other sites", "site_code"] = "other"
out = (d.groupby(["sex", "site_rank", "site_code", "site", "immediate_cause"], as_index=False)["deaths"].sum())
out.insert(0, "years", f"{years['a']}-{years['b']}")
out.to_csv(sm.output.table, sep="\t", index=False)
pd.DataFrame(excluded).to_csv(sm.output.excluded, sep="\t", index=False)
print(f"{years['a']}-{years['b']}: {out['deaths'].sum():,} deaths kept; excluded {excluded}", file=sys.stderr)
print(out.groupby("immediate_cause")["deaths"].sum().sort_values(ascending=False).to_string(), file=sys.stderr)
