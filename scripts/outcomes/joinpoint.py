"""Joinpoint regression of the yearly age-standardised death rates of the outcomes (Python implementation).

Snakemake script, adapted from the archived cancer project (scripts/mortality/joinpoint.py, commit 5b7073a). For each
series x area x sex of results/<group>/asr_by_year.tsv (rate column config `outcomes.joinpoint.rate`):

- model: ln(rate) = continuous piecewise-linear function of year (columns 1, x, (x - tau_1)+, ..., (x - tau_k)+),
  weighted least squares with weights 1 / Var(ln rate) = (rate / SE)^2;
- joinpoints at observed years, every allowed placement fitted for k = 0..max_joinpoints (grid search), the lowest
  weighted SSE kept; at least `min_obs_end` observations between a joinpoint and either end and `min_obs_between`
  between two joinpoints;
- number of joinpoints: lowest BIC = n ln(SSE / n) + p ln(n), p = 2k + 2;
- APC of each segment = 100 (exp(slope) - 1); AAPC = 100 (exp(sum_s w_s slope_s) - 1), w_s = segment share of the
  period; 95% CI and p from the t distribution with n - p df, conditional on the joinpoint locations (as NCI Joinpoint).

This mirrors the NCI Joinpoint method with BIC selection; it is not the NCI program (whose default selection is a
permutation test). Series with a year without deaths (ln undefined) are skipped and listed in the AAPC table.
Sensitivity (config `outcomes.joinpoint.sensitivity`): each series refitted in other scenarios (before COVID-19 only,
without the COVID-19 years); per scenario the joinpoints, the AAPC over a window common to all scenarios and the lag-1
autocorrelation of the standardised residuals.
"""
import itertools
import sys

import numpy as np
import pandas as pd
from scipy import stats

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config["outcomes"]["joinpoint"]
asr = pd.read_csv(sm.input.asr, sep="\t")
rate_col = cfg["rate"]


def design(x, taus):
    return np.column_stack([np.ones_like(x), x] + [np.clip(x - t, 0, None) for t in taus])


def wls(X, y, w):
    sw = np.sqrt(w)
    beta, *_ = np.linalg.lstsq(X * sw[:, None], y * sw, rcond=None)
    resid = y - X @ beta
    return beta, float(np.sum(w * resid ** 2))


def placements(n, k, end, between):
    """Index tuples of k joinpoints over n observations that respect the minimum spacing."""
    for c in itertools.combinations(range(end, n - end), k):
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
                         apc_hi=100 * np.expm1(slope + tcrit * sd), p_value=2 * stats.t.sf(abs(slope / sd), df)))
    lengths = np.diff(bounds).astype(float)
    cbar = sum(l * c for l, c in zip(lengths, contrasts)) / lengths.sum()
    slope, sd = cbar @ best["beta"], np.sqrt(cbar @ cov @ cbar)
    aapc = dict(n_joinpoints=best["k"], joinpoints=",".join(str(int(years[i])) for i in best["idx"]),
                start=int(years[0]), end=int(years[-1]), aapc=100 * np.expm1(slope),
                aapc_lo=100 * np.expm1(slope - tcrit * sd), aapc_hi=100 * np.expm1(slope + tcrit * sd),
                p_value=2 * stats.t.sf(abs(slope / sd), df), df=df)
    fitted = np.exp(X @ best["beta"])
    z = (y - X @ best["beta"]) * np.sqrt(w)
    aapc["resid_lag1_autocorr"] = float(np.corrcoef(z[:-1], z[1:])[0, 1])
    model = dict(beta=best["beta"], cov=cov, tcrit=tcrit, bounds=bounds, contrasts=contrasts)
    return segs, aapc, fitted, selection, model


def aapc_window(model, a, b):
    """AAPC (95% CI) of a fitted model over the years a..b (segment slopes weighted by overlap)."""
    bounds = model["bounds"]
    w = np.array([max(0.0, min(b, bounds[s + 1]) - max(a, bounds[s])) for s in range(len(bounds) - 1)]) / (b - a)
    cbar = sum(wi * c for wi, c in zip(w, model["contrasts"]))
    slope, sd = cbar @ model["beta"], np.sqrt(cbar @ model["cov"] @ cbar)
    t = model["tcrit"]
    return 100 * np.expm1(slope), 100 * np.expm1(slope - t * sd), 100 * np.expm1(slope + t * sd)


sens_cfg = cfg["sensitivity"]
win_a, win_b = sens_cfg["common_window"]
seg_rows, aapc_rows, fit_rows, sel_rows, sens_rows = [], [], [], [], []
for (series, area, sex), s in asr.groupby(["series", "area", "sex"], sort=False):
    s = s.sort_values("year")
    key = dict(series=series, label=s["label"].iloc[0], area=area, sex=sex)
    if (s["deaths"] == 0).any():
        zero = ",".join(map(str, s.loc[s["deaths"] == 0, "year"]))
        aapc_rows.append(key | dict(skipped=f"no deaths in {zero}"))
        print(f"{series} / {area} / {sex}: skipped (no deaths in {zero})", file=sys.stderr)
        continue
    years, rate = s["year"].to_numpy(), s[rate_col].to_numpy()
    se = (s[f"{rate_col}_hi"] - s[rate_col]).to_numpy() / 1.96
    segs, aapc, fitted, sel, model = fit_series(years, rate, se, cfg["max_joinpoints"])
    scen = {"main": (np.ones(len(years), bool), cfg["max_joinpoints"], model, aapc)}
    for name, sc in sens_cfg["scenarios"].items():
        keep = (years >= sc.get("first_year", years[0])) & (years <= sc.get("last_year", years[-1]))
        keep &= ~np.isin(years, sc.get("exclude_years", []))
        _, a_, _, _, m_ = fit_series(years[keep], rate[keep], se[keep], sc["max_joinpoints"])
        scen[name] = (keep, sc["max_joinpoints"], m_, a_)
    for name, (keep, mk, m_, a_) in scen.items():
        w_aapc = aapc_window(m_, win_a, win_b)
        sens_rows.append(key | dict(scenario=name, years=f"{years[keep][0]}-{years[keep][-1]}",
                                    n_years=int(keep.sum()), max_joinpoints=mk, n_joinpoints=a_["n_joinpoints"],
                                    joinpoints=a_["joinpoints"], aapc_own_period=a_["aapc"],
                                    window=f"{win_a}-{win_b}", aapc_window=w_aapc[0], aapc_window_lo=w_aapc[1],
                                    aapc_window_hi=w_aapc[2], resid_lag1_autocorr=a_["resid_lag1_autocorr"]))
    w_main = aapc_window(model, win_a, win_b)
    seg_rows += [key | r for r in segs]
    aapc_rows.append(key | aapc | dict(window=f"{win_a}-{win_b}", aapc_window=w_main[0], aapc_window_lo=w_main[1],
                                       aapc_window_hi=w_main[2], skipped=""))
    fit_rows += [key | dict(year=int(y), rate=r, fitted=f) for y, r, f in zip(years, rate, fitted)]
    sel_rows += [key | r for r in sel]
    print(f"{series} / {area} / {sex}: {aapc['n_joinpoints']} joinpoints ({aapc['joinpoints'] or '-'}), "
          f"AAPC {aapc['aapc']:+.2f}% ({aapc['aapc_lo']:+.2f}; {aapc['aapc_hi']:+.2f})", file=sys.stderr)

pd.DataFrame(seg_rows).to_csv(sm.output.segments, sep="\t", index=False, float_format="%.4f")
pd.DataFrame(aapc_rows).to_csv(sm.output.aapc, sep="\t", index=False, float_format="%.4f")
pd.DataFrame(fit_rows).to_csv(sm.output.fitted, sep="\t", index=False, float_format="%.4f")
pd.DataFrame(sel_rows).to_csv(sm.output.selection, sep="\t", index=False, float_format="%.4f")
pd.DataFrame(sens_rows).to_csv(sm.output.sensitivity, sep="\t", index=False, float_format="%.4f")
