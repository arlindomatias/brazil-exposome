"""Joinpoint regression of yearly age-standardised cancer death rates (Python implementation).

Snakemake script. For each site x sex series of config `joinpoint.area` (results/asr_by_year.tsv):

- model: ln(ASR) = continuous piecewise-linear function of year, i.e. columns 1, x, (x - tau_1)+, ...,
  (x - tau_k)+, fitted by weighted least squares with weights 1 / Var(ln ASR) = (ASR / SE)^2;
- joinpoints tau at observed years; for each k = 0..max_joinpoints every allowed placement is fitted
  (grid search) and the one with the lowest weighted SSE is kept; at least `min_obs_end` observations
  between a joinpoint and either end, and `min_obs_between` between two joinpoints (joinpoints excluded);
- number of joinpoints: lowest BIC = n ln(SSE / n) + p ln(n), with p = 2k + 2 (intercept, first slope,
  and a slope change plus a location per joinpoint);
- APC of each segment = 100 (exp(slope) - 1); AAPC over the whole period = 100 (exp(sum_s w_s slope_s) - 1)
  with w_s = segment length / period length; 95% CI and p-value from the t distribution with n - p degrees
  of freedom, conditional on the selected joinpoint locations (as in the NCI Joinpoint program).

This mirrors the NCI Joinpoint method with BIC selection; it is not the NCI program and its results can
differ slightly (the program's default selection is a permutation test).
Sensitivity (config `joinpoint.sensitivity`): every series is refitted in other scenarios (e.g. before
COVID-19 only, or without the COVID-19 years); for each scenario the script records the joinpoints, the
AAPC over a window common to all scenarios, and the lag-1 autocorrelation of the standardised residuals.
Writes results/joinpoint_segments.tsv, results/joinpoint_aapc.tsv, results/joinpoint_fitted.tsv,
results/joinpoint_model_selection.tsv and results/joinpoint_sensitivity.tsv.
"""
import itertools
import sys

import numpy as np
import pandas as pd
from scipy import stats

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")

cfg = sm.config["joinpoint"]
sex_only = sm.config["asr"].get("sex_only", {})
asr = pd.read_csv(sm.input.asr, sep="\t")
asr = asr[asr["area"] == cfg["area"]]


def design(x, taus):
    return np.column_stack([np.ones_like(x), x] + [np.clip(x - t, 0, None) for t in taus])


def wls(X, y, w):
    sw = np.sqrt(w)
    beta, *_ = np.linalg.lstsq(X * sw[:, None], y * sw, rcond=None)
    resid = y - X @ beta
    return beta, float(np.sum(w * resid ** 2))


def placements(n, k, end, between):
    """Index tuples of k joinpoints over n observations that respect the minimum spacing."""
    idx = range(end, n - end)
    for c in itertools.combinations(idx, k):
        if all(b - a - 1 >= between for a, b in zip(c, c[1:])):
            yield c


def fit_series(years, rate, se, max_k):
    x = (years - years[0]).astype(float)
    y = np.log(rate)
    w = (rate / se) ** 2
    n = len(x)
    selection, best = [], None
    for k in range(max_k + 1):
        cands = [((), *wls(design(x, []), y, w))] if k == 0 else [
            (c, *wls(design(x, x[list(c)]), y, w))
            for c in placements(n, k, cfg["min_obs_end"], cfg["min_obs_between"])]
        if not cands:
            break
        c, beta, sse = min(cands, key=lambda t: t[2])
        p = 2 * k + 2
        bic = n * np.log(sse / n) + p * np.log(n)
        selection.append(dict(k=k, joinpoints=",".join(str(int(years[i])) for i in c), sse=sse, bic=bic))
        if best is None or bic < best["bic"]:
            best = dict(k=k, idx=c, beta=beta, sse=sse, bic=bic, p=p)
    # Covariance of the selected fit (weighted residual variance)
    X = design(x, x[list(best["idx"])])
    df = n - best["p"]
    sigma2 = best["sse"] / df
    cov = sigma2 * np.linalg.inv(X.T @ (X * w[:, None]))
    tcrit = stats.t.ppf(0.975, df)
    bounds = [years[0]] + [years[i] for i in best["idx"]] + [years[-1]]
    segs, contrasts = [], []
    for s in range(best["k"] + 1):
        cvec = np.zeros(X.shape[1])
        cvec[1:2 + s] = 1  # first slope + the slope changes so far
        slope, sd = cvec @ best["beta"], np.sqrt(cvec @ cov @ cvec)
        contrasts.append(cvec)
        segs.append(dict(segment=s + 1, start=int(bounds[s]), end=int(bounds[s + 1]),
                         apc=100 * np.expm1(slope), apc_lo=100 * np.expm1(slope - tcrit * sd),
                         apc_hi=100 * np.expm1(slope + tcrit * sd),
                         p_value=2 * stats.t.sf(abs(slope / sd), df)))
    lengths = np.diff(bounds).astype(float)
    cbar = sum(l * c for l, c in zip(lengths, contrasts)) / lengths.sum()
    slope, sd = cbar @ best["beta"], np.sqrt(cbar @ cov @ cbar)
    aapc = dict(n_joinpoints=best["k"], joinpoints=",".join(str(int(years[i])) for i in best["idx"]),
                start=int(years[0]), end=int(years[-1]), aapc=100 * np.expm1(slope),
                aapc_lo=100 * np.expm1(slope - tcrit * sd), aapc_hi=100 * np.expm1(slope + tcrit * sd),
                p_value=2 * stats.t.sf(abs(slope / sd), df), df=df)
    fitted = np.exp(X @ best["beta"])
    # Lag-1 autocorrelation of the standardised residuals (independent errors are assumed)
    z = (y - X @ best["beta"]) * np.sqrt(w)
    aapc["resid_lag1_autocorr"] = float(np.corrcoef(z[:-1], z[1:])[0, 1])
    model = dict(beta=best["beta"], cov=cov, tcrit=tcrit, df=df, bounds=bounds, contrasts=contrasts)
    return segs, aapc, fitted, selection, model


def aapc_window(model, a, b):
    """AAPC (95% CI) of a fitted model over the years a..b (segment slopes weighted by overlap)."""
    bounds, w = model["bounds"], []
    for s in range(len(bounds) - 1):
        w.append(max(0.0, min(b, bounds[s + 1]) - max(a, bounds[s])))
    w = np.array(w) / (b - a)
    cbar = sum(wi * c for wi, c in zip(w, model["contrasts"]))
    slope, sd = cbar @ model["beta"], np.sqrt(cbar @ model["cov"] @ cbar)
    t = model["tcrit"]
    return 100 * np.expm1(slope), 100 * np.expm1(slope - t * sd), 100 * np.expm1(slope + t * sd)


sens_cfg = cfg["sensitivity"]
win_a, win_b = sens_cfg["common_window"]
seg_rows, aapc_rows, fit_rows, sel_rows, sens_rows = [], [], [], [], []
for site in asr["site"].unique():
    sexes = [sex_only[site]] if site in sex_only else (["all", "male", "female"] if site == "All cancers"
                                                       else ["male", "female"])
    for sex in sexes:
        s = asr[(asr["site"] == site) & (asr["sex"] == sex)].sort_values("year")
        if (s["deaths"] == 0).any():
            raise ValueError(f"{site} / {sex}: years with zero deaths, ln(ASR) undefined")
        se = (s["asr_hi"] - s["asr"]).to_numpy() / 1.96
        years, rate = s["year"].to_numpy(), s["asr"].to_numpy()
        segs, aapc, fitted, sel, model = fit_series(years, rate, se, cfg["max_joinpoints"])
        scen = {"main": (np.ones(len(years), bool), cfg["max_joinpoints"], model, aapc)}
        for name, sc in sens_cfg["scenarios"].items():
            keep = (years >= sc.get("first_year", years[0])) & (years <= sc.get("last_year", years[-1]))
            keep &= ~np.isin(years, sc.get("exclude_years", []))
            _, a_, _, _, m_ = fit_series(years[keep], rate[keep], se[keep], sc["max_joinpoints"])
            scen[name] = (keep, sc["max_joinpoints"], m_, a_)
        for name, (keep, mk, m_, a_) in scen.items():
            w_aapc = aapc_window(m_, win_a, win_b)
            sens_rows.append(dict(site=site, sex=sex, scenario=name, years=f"{years[keep][0]}-{years[keep][-1]}",
                                  n_years=int(keep.sum()), max_joinpoints=mk, n_joinpoints=a_["n_joinpoints"],
                                  joinpoints=a_["joinpoints"], aapc_own_period=a_["aapc"],
                                  aapc_window=w_aapc[0], aapc_window_lo=w_aapc[1], aapc_window_hi=w_aapc[2],
                                  resid_lag1_autocorr=a_["resid_lag1_autocorr"]))
        key = dict(site=site, sex=sex)
        seg_rows += [key | r for r in segs]
        aapc_rows.append(key | aapc)
        fit_rows += [key | dict(year=int(y), asr=r, fitted=f) for y, r, f in zip(years, rate, fitted)]
        sel_rows += [key | r for r in sel]
        print(f"{site} / {sex}: {aapc['n_joinpoints']} joinpoints ({aapc['joinpoints'] or '-'}), "
              f"AAPC {aapc['aapc']:.2f}%", file=sys.stderr)

pd.DataFrame(seg_rows).to_csv(sm.output.segments, sep="\t", index=False, float_format="%.4f")
pd.DataFrame(aapc_rows).to_csv(sm.output.aapc, sep="\t", index=False, float_format="%.4f")
pd.DataFrame(fit_rows).to_csv(sm.output.fitted, sep="\t", index=False, float_format="%.4f")
pd.DataFrame(sel_rows).to_csv(sm.output.selection, sep="\t", index=False, float_format="%.4f")
sens = pd.DataFrame(sens_rows)
sens.insert(6, "window", f"{win_a}-{win_b}")
sens.to_csv(sm.output.sensitivity, sep="\t", index=False, float_format="%.4f")
