"""STL decomposition of the monthly cancer death series (Snakemake script).

Input: results/deaths_by_month.tsv (year, month, deaths). Two series are decomposed with statsmodels STL
(period, windows and robustness from config `stl`), both on the log scale (multiplicative model):
- "deaths": the monthly count;
- "deaths_per_day": count / days in the month (leap years included), which removes the calendar effect;
- "all_deaths_per_day": deaths of all causes per day (input `all_causes`: deaths per year x month x state;
  records without a month are left out), the reference for the seasonality of cancer deaths.

Components are returned on the log scale and as % effects: seasonal_pct = 100 (exp(seasonal) - 1), etc.
Strength of trend and seasonality (Wang, Smith & Hyndman 2006):
F_T = max(0, 1 - Var(R) / Var(T + R)), F_S = max(0, 1 - Var(R) / Var(S + R)).
Residual diagnostics: autocorrelation (ACF) and partial autocorrelation (PACF) of the remainder (log scale)
up to `diagnostics.max_lag`, and Ljung-Box tests, for the whole series and for the months before
`diagnostics.split_year` (the COVID-19 years are a run of low months that the remainder cannot absorb).
Writes results/stl_monthly.tsv, results/stl_seasonal_by_month.tsv, results/stl_summary.tsv,
results/stl_residual_acf.tsv and results/stl_ljungbox.tsv.
"""
import calendar
import sys

import numpy as np
import pandas as pd
from statsmodels.stats.diagnostic import acorr_ljungbox
from statsmodels.tsa.seasonal import STL
from statsmodels.tsa.stattools import acf, pacf

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config["stl"]

m = pd.read_csv(sm.input.monthly, sep="\t").sort_values(["year", "month"]).reset_index(drop=True)
m["days"] = [calendar.monthrange(y, mo)[1] for y, mo in zip(m["year"], m["month"])]
m["deaths_per_day"] = m["deaths"] / m["days"]
allc = pd.read_csv(sm.input.all_causes, sep="\t").dropna(subset=["month"])
allc = allc.groupby(["year", "month"], as_index=False)["deaths_all"].sum().astype(int)
m = m.merge(allc, on=["year", "month"], how="left", validate="one_to_one")
if m["deaths_all"].isna().any():
    raise ValueError("Months without all-cause deaths")
m["all_deaths_per_day"] = m["deaths_all"] / m["days"]
idx = pd.PeriodIndex.from_fields(year=m["year"], month=m["month"], freq="M")
if len(idx) != idx.max().ordinal - idx.min().ordinal + 1:
    raise ValueError("Monthly series has gaps")

diag = cfg["diagnostics"]
rows, summary, by_month, acf_rows, lb_rows = [], [], [], [], []
for series in ["deaths", "deaths_per_day", "all_deaths_per_day"]:
    y = pd.Series(np.log(m[series].to_numpy(float)), index=idx.to_timestamp())
    res = STL(y, period=cfg["period"], seasonal=cfg["seasonal_window"], trend=cfg["trend_window"],
              robust=cfg["robust"]).fit()
    T, S, R = res.trend.to_numpy(), res.seasonal.to_numpy(), res.resid.to_numpy()
    out = m[["year", "month"]].copy()
    out["series"] = series
    out["observed"] = m[series]
    out["trend"] = np.exp(T)                         # same unit as the series
    out["seasonal_pct"] = 100 * np.expm1(S)          # % above/below the trend due to the month
    out["remainder_pct"] = 100 * np.expm1(R)         # % left after trend and season
    out["seasonally_adjusted"] = np.exp(T + R)
    out["robust_weight"] = res.weights.to_numpy()
    rows.append(out)
    f_t = max(0.0, 1 - np.var(R) / np.var(T + R))
    f_s = max(0.0, 1 - np.var(R) / np.var(S + R))
    big = out.loc[out["remainder_pct"].abs().idxmax()]
    summary.append(dict(series=series, n_months=len(out), strength_trend=f_t, strength_seasonal=f_s,
                        seasonal_range_pct=out["seasonal_pct"].max() - out["seasonal_pct"].min(),
                        remainder_sd_pct=out["remainder_pct"].std(),
                        largest_remainder_month=f"{int(big['year'])}-{int(big['month']):02d}",
                        largest_remainder_pct=big["remainder_pct"],
                        n_downweighted=int((out["robust_weight"] < 0.5).sum())))
    g = out.groupby("month")["seasonal_pct"]
    first10 = out[out["year"] < out["year"].min() + 10].groupby("month")["seasonal_pct"].mean()
    last10 = out[out["year"] > out["year"].max() - 10].groupby("month")["seasonal_pct"].mean()
    by_month.append(pd.DataFrame({"series": series, "month": g.mean().index, "seasonal_pct_mean": g.mean().values,
                                  "seasonal_pct_min": g.min().values, "seasonal_pct_max": g.max().values,
                                  "seasonal_pct_first_decade": first10.values,
                                  "seasonal_pct_last_decade": last10.values}))
    periods = {f"{out['year'].min()}-{out['year'].max()}": np.ones(len(out), bool),
               f"{out['year'].min()}-{diag['split_year'] - 1}": (out["year"] < diag["split_year"]).to_numpy()}
    for period, keep in periods.items():
        r_ = R[keep]
        n, L = len(r_), diag["max_lag"]
        acf_rows.append(pd.DataFrame({"series": series, "period": period, "lag": np.arange(1, L + 1),
                                      "acf": acf(r_, nlags=L)[1:], "pacf": pacf(r_, nlags=L)[1:],
                                      "bound": 1.96 / np.sqrt(n), "n_months": n}))
        lb = acorr_ljungbox(r_, lags=diag["ljungbox_lags"])
        lb_rows.append(pd.DataFrame({"series": series, "period": period, "lags": diag["ljungbox_lags"],
                                     "q_statistic": lb["lb_stat"].to_numpy(), "p_value": lb["lb_pvalue"].to_numpy(),
                                     "n_months": n}))
    print(f"{series}: F_T {f_t:.3f}, F_S {f_s:.3f}", file=sys.stderr)

pd.concat(rows).to_csv(sm.output.components, sep="\t", index=False, float_format="%.4f")
pd.concat(by_month).to_csv(sm.output.by_month, sep="\t", index=False, float_format="%.4f")
pd.DataFrame(summary).to_csv(sm.output.summary, sep="\t", index=False, float_format="%.4f")
pd.concat(acf_rows).to_csv(sm.output.acf, sep="\t", index=False, float_format="%.4f")
pd.concat(lb_rows).to_csv(sm.output.ljungbox, sep="\t", index=False, float_format="%.6g")
