"""STL seasonal pattern of cancer deaths per day, Brazil and regions (Snakemake script).

Input: deaths per year x month x state (`all_causes` table, column deaths_cancer; records without a valid
month left out) and data/uf_regions.tsv. For each area: deaths per day (count / days in the month), STL on the
log scale with the settings of config `stl` (same as the national decomposition). Writes
results/stl_seasonal_by_region.tsv: mean, minimum and maximum seasonal effect (%) per area and month, and
results/stl_region_summary.tsv: strength of seasonality and seasonal range per area.
"""
import calendar
import sys

import numpy as np
import pandas as pd
from statsmodels.tsa.seasonal import STL

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config["stl"]

d = pd.read_csv(sm.input.all_causes, sep="\t", dtype={"uf": str})
bad = ~d["month"].between(1, 12)                    # no month, or month 00 (incomplete date of death)
print(f"left out (no valid month): {int(d.loc[bad, 'deaths_cancer'].sum())} cancer deaths", file=sys.stderr)
d = d[~bad].copy()
d["month"] = d["month"].astype(int)
ufs = pd.read_csv(sm.input.ufs, sep="\t", dtype={"uf": str})
d = d.merge(ufs[["uf", "region"]], on="uf", how="left", validate="many_to_one")
if d["region"].isna().any():
    raise ValueError("States without a region")

rows, summ = [], []
areas = [("Brazil", d)] + [(r, d[d["region"] == r]) for r in ufs["region"].drop_duplicates()]
for area, g in areas:
    m = g.groupby(["year", "month"], as_index=False)["deaths_cancer"].sum().sort_values(["year", "month"])
    if len(m) != (m["year"].max() - m["year"].min() + 1) * 12:
        raise ValueError(f"{area}: monthly series has gaps")
    days = np.array([calendar.monthrange(y, mo)[1] for y, mo in zip(m["year"], m["month"])])
    idx = pd.PeriodIndex.from_fields(year=m["year"], month=m["month"], freq="M").to_timestamp()
    y = pd.Series(np.log(m["deaths_cancer"].to_numpy(float) / days), index=idx)
    res = STL(y, period=cfg["period"], seasonal=cfg["seasonal_window"], trend=cfg["trend_window"],
              robust=cfg["robust"]).fit()
    S, R = res.seasonal.to_numpy(), res.resid.to_numpy()
    pct = pd.DataFrame({"month": m["month"].to_numpy(), "seasonal_pct": 100 * np.expm1(S)})
    g2 = pct.groupby("month")["seasonal_pct"]
    rows.append(pd.DataFrame({"area": area, "month": range(1, 13), "seasonal_pct_mean": g2.mean().values,
                              "seasonal_pct_min": g2.min().values, "seasonal_pct_max": g2.max().values}))
    mean = g2.mean()
    summ.append(dict(area=area, first_year=int(m["year"].min()), last_year=int(m["year"].max()),
                     deaths=int(m["deaths_cancer"].sum()),
                     mean_deaths_per_day_last_year=float((m["deaths_cancer"] / days)[m["year"] == m["year"].max()].mean()),
                     strength_seasonal=max(0.0, 1 - np.var(R) / np.var(S + R)),
                     peak_month=int(mean.idxmax()), peak_pct=mean.max(),
                     trough_month=int(mean.idxmin()), trough_pct=mean.min(), mean_range_pct=mean.max() - mean.min(),
                     remainder_sd_pct=float(np.std(100 * np.expm1(R), ddof=1))))
    print(f"{area}: F_S {summ[-1]['strength_seasonal']:.2f}, range {summ[-1]['mean_range_pct']:.1f}", file=sys.stderr)

pd.concat(rows).to_csv(sm.output.by_region, sep="\t", index=False, float_format="%.4f")
pd.DataFrame(summ).to_csv(sm.output.summary, sep="\t", index=False, float_format="%.4f")
