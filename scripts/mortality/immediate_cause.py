"""Seasonality of cancer deaths by immediate cause of death (Snakemake script).

The immediate cause is the first ICD-10 code of line A of the death certificate (`LINHAA`, the condition
that directly led to death; the underlying cause is cancer for every record). Codes are grouped with
config `immediate_cause.groups` (ordered; a code goes to the first group whose prefixes match it; codes
matching no group go to "Other causes"). Records with an empty line A are counted and left out.
Years from `immediate_cause.first_year` (line A is poorly filled before), to the last year in the database.

For each group: deaths per day (count / days in month), STL on the log scale with the settings of config
`stl` (same as the national decomposition). Writes results/immediate_cause_by_month.tsv (deaths per year,
month and group), results/immediate_cause_seasonal.tsv (mean, min and max seasonal effect per group and
month) and results/immediate_cause_summary.tsv (deaths, share, peak, trough, range, strength of seasonality).
"""
import calendar
import sqlite3
import sys

import numpy as np
import pandas as pd
from statsmodels.tsa.seasonal import STL

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config["immediate_cause"]
stl = sm.config["stl"]

con = sqlite3.connect(f"file:{sm.input.db}?mode=ro", uri=True)
d = pd.read_sql_query(
    f"""SELECT CAST(ANO AS INTEGER) AS year, CAST(substr(DTOBITO, 3, 2) AS INTEGER) AS month,
               CASE WHEN COALESCE(LINHAA, '') = '' THEN '' ELSE substr(LINHAA, 2, 3) END AS code,
               COUNT(*) AS deaths
        FROM {sm.config['input']['table']}
        WHERE CAST(ANO AS INTEGER) >= {int(cfg['first_year'])} AND length(DTOBITO) = 8
        GROUP BY year, month, code""", con)
con.close()

blank = int(d.loc[d["code"] == "", "deaths"].sum())
d = d[d["code"] != ""].copy()


def group_of(code):
    for name, prefixes in cfg["groups"].items():
        if any(code.startswith(p) for p in prefixes):
            return name
    return "Other causes"


codes = pd.Series(d["code"].unique())
d["group"] = d["code"].map(dict(zip(codes, codes.map(group_of))))
groups = list(cfg["groups"]) + ["Other causes"]
monthly = (d.groupby(["year", "month", "group"])["deaths"].sum().unstack(fill_value=0)
           .reindex(columns=groups, fill_value=0))
monthly["All cancer deaths"] = monthly.sum(axis=1)
monthly = monthly.sort_index()
years = monthly.index.get_level_values("year")
if len(monthly) != (years.max() - years.min() + 1) * 12:
    raise ValueError("Monthly series has gaps")
days = np.array([calendar.monthrange(y, m)[1] for y, m in monthly.index])
idx = pd.PeriodIndex.from_fields(year=years.to_numpy(), month=monthly.index.get_level_values("month").to_numpy(),
                                 freq="M").to_timestamp()

seasonal, summary = [], []
total = monthly["All cancer deaths"].sum()
for g in ["All cancer deaths"] + groups:
    y = pd.Series(np.log(monthly[g].to_numpy(float) / days), index=idx)
    res = STL(y, period=stl["period"], seasonal=stl["seasonal_window"], trend=stl["trend_window"],
              robust=stl["robust"]).fit()
    S, R = res.seasonal.to_numpy(), res.resid.to_numpy()
    pct = pd.Series(100 * np.expm1(S), index=monthly.index.get_level_values("month"))
    by = pct.groupby(level=0)
    mean = by.mean()
    seasonal.append(pd.DataFrame({"group": g, "month": mean.index, "seasonal_pct_mean": mean.values,
                                  "seasonal_pct_min": by.min().values, "seasonal_pct_max": by.max().values}))
    first_y, last_y = monthly[g].xs(years.min(), level="year").sum(), monthly[g].xs(years.max(), level="year").sum()
    summary.append(dict(group=g, first_year=int(years.min()), last_year=int(years.max()),
                        deaths=int(monthly[g].sum()), share_pct=100 * monthly[g].sum() / total,
                        share_first_year_pct=100 * first_y / monthly["All cancer deaths"].xs(years.min(), level="year").sum(),
                        share_last_year_pct=100 * last_y / monthly["All cancer deaths"].xs(years.max(), level="year").sum(),
                        peak_month=int(mean.idxmax()), peak_pct=mean.max(), trough_month=int(mean.idxmin()),
                        trough_pct=mean.min(), mean_range_pct=mean.max() - mean.min(),
                        strength_seasonal=max(0.0, 1 - np.var(R) / np.var(S + R)), blank_line_a=blank))
    print(f"{g}: share {summary[-1]['share_pct']:.1f}%, range {summary[-1]['mean_range_pct']:.1f}", file=sys.stderr)

monthly.reset_index().melt(id_vars=["year", "month"], var_name="group", value_name="deaths").to_csv(
    sm.output.monthly, sep="\t", index=False)
pd.concat(seasonal).to_csv(sm.output.seasonal, sep="\t", index=False, float_format="%.4f")
pd.DataFrame(summary).to_csv(sm.output.summary, sep="\t", index=False, float_format="%.4f")
print(f"blank line A: {blank:,} deaths left out", file=sys.stderr)
