"""STL decomposition of SUS malignant cancer cases per day, Brazil (Snakemake script).

Input: data/painel_cases_month.tsv (year, month, region, category, cases; month of diagnosis). Series: cases of
category "malignant" summed over regions, divided by the days in the month (leap years included), for each period of
config `painel.stl.periods`: the analysis period (complete recording from May 2018, no reporting lag) and the
period before the recording change (until April 2018 the Painel recorded pathology only for breast and cervix;
other cancers entered only through a treatment record, so that series is mostly cases reaching treatment).
Diagnoses are made by pathology services on working days, so the per-day series still carries the working
calendar (weekends, Easter, Carnival, holidays). Dividing by working days instead over-corrects (tried
2026-12-04: months with more holidays end up above the trend), so calendar days are used and the working
calendar is measured instead (check below).
Decomposed with statsmodels STL on the log scale (multiplicative): period, trend window and robustness of
config `stl` (as the death series); seasonal window and degree from config `painel.stl` (a degree-0 smoother
longer than the series holds the seasonal pattern constant: robust mean of each calendar month).

Check: the detrended series (log observed / trend) of the months kept by the robust fit (weight >= 0.5) is
correlated with the log share of working days of the month (working_days.py: weekdays minus national
holidays and Carnival); the slope is the elasticity of cases to working days (1 = proportional).

Outputs (one block per period): results/painel_stl_monthly.tsv (period, year, month, cases, days, working days, observed cases per day,
trend, seasonal and remainder as %, seasonally adjusted value, robust weight), results/painel_stl_summary.tsv
(strengths of trend and seasonality, seasonal range, remainder SD, peak and trough months, down-weighted months,
working-day correlation and elasticity).
"""
import calendar
import sys

import numpy as np
import pandas as pd
from statsmodels.tsa.seasonal import STL

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.scriptdir)
from working_days import working_days  # noqa: E402

cfg = sm.config["stl"]
pcfg = sm.config["painel"]["stl"]
monthly = pd.read_csv(sm.input.month, sep="\t")
comps, summs = [], []
for first, last in pcfg["periods"]:
    first, last = int(first), int(last)
    m = (monthly[(monthly["category"] == "malignant") & monthly["year"].between(first, last)]
         .groupby(["year", "month"], as_index=False)["cases"].sum().sort_values(["year", "month"]))
    if len(m) != 12 * (last - first + 1):
        raise ValueError(f"{first}-{last}: expected {12 * (last - first + 1)} months, found {len(m)}")
    m["days"] = [calendar.monthrange(y, mo)[1] for y, mo in zip(m["year"], m["month"])]
    m["working_days"] = [working_days(y, mo) for y, mo in zip(m["year"], m["month"])]
    m["cases_per_day"] = m["cases"] / m["days"]
    idx = pd.PeriodIndex.from_fields(year=m["year"], month=m["month"], freq="M").to_timestamp()

    y = pd.Series(np.log(m["cases_per_day"].to_numpy(float)), index=idx)
    res = STL(y, period=cfg["period"], seasonal=pcfg["seasonal_window"], seasonal_deg=pcfg["seasonal_deg"],
              trend=cfg["trend_window"], robust=cfg["robust"]).fit()
    T, S, R = res.trend.to_numpy(), res.seasonal.to_numpy(), res.resid.to_numpy()
    out = m[["year", "month", "cases", "days", "working_days"]].copy()
    out.insert(0, "period", f"{first}-{last}")
    out["observed"] = m["cases_per_day"].to_numpy()
    out["trend"] = np.exp(T)
    out["seasonal_pct"] = 100 * np.expm1(S)
    out["remainder_pct"] = 100 * np.expm1(R)
    out["seasonally_adjusted"] = np.exp(T + R)
    out["robust_weight"] = res.weights.to_numpy()

    f_t = max(0.0, 1 - np.var(R) / np.var(T + R))
    f_s = max(0.0, 1 - np.var(R) / np.var(S + R))
    mean_s = out.groupby("month")["seasonal_pct"].mean()
    big = out.loc[out["remainder_pct"].abs().idxmax()]
    ok = out["robust_weight"] >= 0.5
    detr = np.log(out.loc[ok, "observed"] / out.loc[ok, "trend"])
    wshare = np.log(out.loc[ok, "working_days"] / out.loc[ok, "days"])
    wd_month = out.groupby("month")["working_days"].mean()
    summs.append(dict(period=f"{first}-{last}", series="malignant_cases_per_day", first_year=first, last_year=last,
                      n_months=len(out), strength_trend=f_t, strength_seasonal=f_s,
                      seasonal_range_pct=mean_s.max() - mean_s.min(),
                      peak_month=int(mean_s.idxmax()), peak_pct=mean_s.max(),
                      trough_month=int(mean_s.idxmin()), trough_pct=mean_s.min(),
                      remainder_sd_pct=out["remainder_pct"].std(),
                      largest_remainder_month=f"{int(big['year'])}-{int(big['month']):02d}",
                      largest_remainder_pct=big["remainder_pct"],
                      n_downweighted=int((out["robust_weight"] < 0.5).sum()),
                      trend_first=out["trend"].iloc[0], trend_last=out["trend"].iloc[-1],
                      working_day_months=int(ok.sum()), working_day_corr=float(np.corrcoef(detr, wshare)[0, 1]),
                      working_day_elasticity=float(np.polyfit(wshare, detr, 1)[0]),
                      working_days_min_month=int(wd_month.idxmin()), working_days_min=wd_month.min(),
                      working_days_max_month=int(wd_month.idxmax()), working_days_max=wd_month.max()))
    comps.append(out)
    print(f"{first}-{last}", file=sys.stderr)
    print(pd.Series(summs[-1]).to_string(), file=sys.stderr)
    print(mean_s.round(2).to_string(), file=sys.stderr)

pd.concat(comps).to_csv(sm.output.components, sep="\t", index=False, float_format="%.4f")
pd.DataFrame(summs).to_csv(sm.output.summary, sep="\t", index=False, float_format="%.4f")
