"""Merge the yearly SINASC tables into the analysis tables (Snakemake script).

Inputs: data/sinasc_births/<year>.tsv.gz and data/sinasc_anomalies/<year>.tsv.gz (scripts/births/sinasc_births_year.py).
Federal District codes 53xxxx (administrative regions) -> 530010, as everywhere in the repository. Codes outside the
current IBGE mesh (data/municipality_coordinates.tsv), including codes ending in 0000, are kept and reported per year.

Outputs (repository copies on the SSD, git-ignored):
- data/births_municipality_mother_age.tsv.gz: year, mun, mother_age_group (lower bound, 45 = 45+, empty = unknown),
  births, weight_known, low_weight, very_low_weight, gestation_known, preterm, apgar5_known, low_apgar5,
  anomaly_known, anomaly;
- data/birth_anomalies_municipality.tsv.gz: year, mun, mother_age_group, code (3-character ICD-10 Q code), births;
- results/sinasc_births_summary.tsv: per year, births, % inside the mesh, % of each indicator among known values,
  % unknown, anomalies per 1,000 births (over all births: in 2000 IDANOMAL is absent, so only Q-coded births are
  "known").
"""
import sys

import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
muns = set(pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str})["mun"])
gz = {"method": "gzip", "compresslevel": 6, "mtime": 0}


def df_recode(t):
    t["mun"] = t["mun"].where(~t["mun"].str.startswith("53"), "530010")
    return t


b = df_recode(pd.concat([pd.read_csv(p, sep="\t", dtype={"mun": str, "mother_age_group": "Int64"})
                         for p in sm.input.births], ignore_index=True))
b = b.groupby(["year", "mun", "mother_age_group"], dropna=False).sum().reset_index()
a = df_recode(pd.concat([pd.read_csv(p, sep="\t", dtype={"mun": str, "mother_age_group": "Int64"})
                         for p in sm.input.anomalies], ignore_index=True))
a = a.groupby(["year", "mun", "mother_age_group", "code"], dropna=False)["births"].sum().reset_index()
b.to_csv(sm.output.births, sep="\t", index=False, compression=gz)
a.to_csv(sm.output.anomalies, sep="\t", index=False, compression=gz)

y = b.assign(inside=b["mun"].isin(muns), unknown_age=b["mother_age_group"].isna())
s = y.groupby("year")[[c for c in b.columns if c not in ("year", "mun", "mother_age_group")]].sum()
out = pd.DataFrame({"births": s["births"],
                    "inside_mesh_pct": 100 * y[y["inside"]].groupby("year")["births"].sum() / s["births"],
                    "mother_age_unknown_pct": 100 * y[y["unknown_age"]].groupby("year")["births"].sum().reindex(
                        s.index, fill_value=0) / s["births"]})
for ind, known in [("low_weight", "weight_known"), ("very_low_weight", "weight_known"), ("preterm", "gestation_known"),
                   ("low_apgar5", "apgar5_known")]:
    out[f"{ind}_pct"] = 100 * s[ind] / s[known]
for known in ["weight_known", "gestation_known", "apgar5_known", "anomaly_known"]:
    out[f"{known.replace('_known', '')}_unknown_pct"] = 100 * (1 - s[known] / s["births"])
out["anomaly_per_1000"] = 1000 * s["anomaly"] / s["births"]
out["anomaly_codes_per_1000"] = 1000 * a.groupby("year")["births"].sum() / s["births"]
out.reset_index().to_csv(sm.output.summary, sep="\t", index=False, float_format="%.3f")
print(out.round(2).to_string(), file=sys.stderr)
top = y[~y["inside"]].groupby("mun")["births"].sum().sort_values(ascending=False).head(10)
print(f"codes outside the mesh: {top.to_dict()}", file=sys.stderr)
