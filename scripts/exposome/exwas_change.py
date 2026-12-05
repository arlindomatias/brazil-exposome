"""Change design: change in municipal cancer SMR vs change in the exposome between two censuses (Snakemake script).

Design (Legaz, Moguilner et al., Nat Med 2026, analysis 6 adapted). For municipality i and site s, deaths of period
1 and 2 (config `change.periods`) are Poisson with means E_i1 * theta_i * r_i1 and E_i2 * theta_i * r_i2, where E =
expected deaths of the period (national sex x age rates of that period) and theta_i is ANY fixed characteristic of
the municipality (stable registration quality, genetics, diet, climate, everything that does not change). Given the
total n_i = O_i1 + O_i2, O_i2 is binomial with logit p_i = log(E_i2 / E_i1) + log(r_i2 / r_i1): theta_i cancels
(conditional Poisson = fixed-effects Poisson with two periods). The model for the change in relative risk:

    logit p_i = log(E_i2 / E_i1) + state_i + beta * delta_x_i + delta * x_i1 + gamma' delta_certificate_i

delta_x = exposure in census 2 minus census 1 (config `change.exposure_years`), after log(1 + x) for the variables
of `exwas.log_variables`, divided by the SD of the census-1 level (the z-score unit of the cross-sectional ExWAS, so
exp(beta) is comparable with results/exwas.tsv). State fixed effects allow state-specific trends (registration
improving at different speeds). x_i1 = census-1 level in the same units (model `change_baseline`, main): the change
of most exposures is strongly coupled with their starting level (Spearman -0.84 for illiteracy: the most deprived
municipalities improved most in absolute terms), and the SMR of initially deprived municipalities rose faster
(convergence), so without x_i1 beta mostly measures the starting level (model `change`, kept to show this; found
2026-12-05). exp(delta) = rr_base, the change in SMR per 1 SD of the starting level. delta_certificate = change in % hospital deaths and % unspecified site (all cancer
deaths of the municipality, z-scored). Binomial GLM (statsmodels) with var_weights n, standard errors cluster-robust
by state (also robust to over-dispersion); Benjamini-Hochberg over all site x exposure tests.

Municipalities with no death of the site in either period carry no information (n = 0) and drop out; municipalities
with no cancer death in one period (certificate indicators undefined) and those without exposure values in both
censuses are left out and counted. Population density is recomputed from POPSVS census-year populations.

Outputs: results/exwas_change.tsv (site, exposure, label, domain, model, n, deaths_p1, deaths_p2, rr, rr_lo, rr_hi,
p, q_bh (within model), rr_base, rr_base_lo, rr_base_hi, dispersion, rr_cross, rr_cross_lo, rr_cross_hi) and results/exposome_change.tsv (per exposure: census means,
mean change, SD of the census-1 level, SD of the change in level-SD units, Spearman between censuses).
"""
import sys
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as smapi
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
warnings.simplefilter("ignore")
cfg = sm.config["change"]
y1, y2 = [int(y) for y in cfg["exposure_years"]]
p1, p2 = [f"{p[0]}-{p[1]}" for p in cfg["periods"]]
log_vars = set(sm.config["exwas"]["log_variables"])
adjust = list(cfg["adjust"])

var = pd.read_csv(sm.input.variables, sep="\t")
coords = pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str}).set_index("mun")
long = pd.read_csv(sm.input.long, sep="\t", dtype={"mun": str})
long = long[long["year"].isin([y1, y2]) & (long["variable"] != "population_density")]
census = pd.read_csv(sm.input.census, sep="\t", dtype={"mun": str})
census["value"] = census["population"] / coords["area_km2"].reindex(census["mun"]).to_numpy()
census["variable"] = "population_density"
long = pd.concat([long, census[["mun", "year", "variable", "value"]]])
exposures = [v for v in var["variable"] if v not in set(cfg["exclude"])]
wide = long[long["variable"].isin(exposures)].pivot_table(index="mun", columns=["variable", "year"], values="value")

cert = pd.read_csv(sm.input.certificate, sep="\t", dtype={"mun": str}).pivot(index="mun", columns="period")
oe = pd.read_csv(sm.input.observed, sep="\t", dtype={"mun": str})

# municipalities: exposures in both censuses, cancer deaths in both periods (certificate indicators defined)
muns = wide.dropna().index
n_exp = len(coords.index.difference(muns))
has_cert = cert[[(a, p) for a in adjust for p in (p1, p2)]].dropna().index
n_cert = len(muns.difference(has_cert))
muns = muns.intersection(has_cert).intersection(coords.index)
print(f"{len(muns)} municipalities; {n_exp} without exposure values in both censuses, {n_cert} more without a "
      f"cancer death in one period", file=sys.stderr)

level, delta, stab = {}, {}, []
for v in exposures:
    a, b = wide.loc[muns, (v, y1)], wide.loc[muns, (v, y2)]
    ta, tb = (np.log1p(a), np.log1p(b)) if v in log_vars else (a, b)
    sd = ta.std()
    delta[v] = (tb - ta) / sd
    level[v] = (ta - ta.mean()) / sd
    stab.append(dict(variable=v, label=var.set_index("variable").at[v, "label"],
                     domain=var.set_index("variable").at[v, "domain"], log=v in log_vars, n=len(muns),
                     mean_1=a.mean(), mean_2=b.mean(), mean_change=(b - a).mean(), sd_level_1=sd,
                     sd_change_in_level_sd=delta[v].std(), spearman_censuses=spearmanr(a, b)[0]))
D = pd.DataFrame(delta)
B0 = pd.DataFrame(level).add_prefix("base_")
models = {"change": [], "change_baseline": ["base"]}
C = pd.DataFrame({f"d_{a}": cert.loc[muns, (a, p2)] - cert.loc[muns, (a, p1)] for a in adjust})
C = (C - C.mean()) / C.std()
uf = coords.loc[muns, "uf"].astype(str)
U = pd.get_dummies(uf, prefix="uf", drop_first=True, dtype=float)

cross = pd.read_csv(sm.input.cross, sep="\t")
cross = cross[cross["model"] == "adjusted"].set_index(["site", "exposure"])
lab = dict(zip(var["variable"], var["label"]))
dom = dict(zip(var["variable"], var["domain"]))


def fit(endog, n, offset, design, groups):
    model = smapi.GLM(endog, smapi.add_constant(design, has_constant="add"), family=smapi.families.Binomial(),
                      offset=offset, var_weights=n)
    return model.fit(cov_type="cluster", cov_kwds={"groups": groups})


rows = []
for site in sm.config["asr"]["sites"]:
    s = oe[oe["site"] == site].pivot(index="mun", columns="period", values=["observed", "expected"]).reindex(muns)
    o1, o2 = s[("observed", p1)].fillna(0), s[("observed", p2)].fillna(0)
    e1, e2 = s[("expected", p1)], s[("expected", p2)]
    keep = ((o1 + o2) > 0) & (e1 > 0) & (e2 > 0)
    n = (o1 + o2)[keep]
    endog = (o2[keep] / n).to_numpy()
    offset = np.log(e2[keep] / e1[keep]).to_numpy()
    groups = pd.factorize(uf[keep])[0]
    base = pd.concat([C[keep], U[keep]], axis=1)
    null = fit(endog, n.to_numpy(), offset, base, groups)
    disp = null.pearson_chi2 / null.df_resid
    for v in exposures:
        cr = cross.loc[(site, v)] if (site, v) in cross.index else None
        for model, extra in models.items():
            cols = [D.loc[keep, [v]]] + ([B0.loc[keep, [f"base_{v}"]]] if extra else [])
            r = fit(endog, n.to_numpy(), offset, pd.concat(cols + [base], axis=1), groups)
            b, se = r.params[v], r.bse[v]
            row = dict(site=site, exposure=v, label=lab[v], domain=dom[v], model=model, n=int(keep.sum()),
                       deaths_p1=int(o1[keep].sum()), deaths_p2=int(o2[keep].sum()), rr=np.exp(b),
                       rr_lo=np.exp(b - 1.96 * se), rr_hi=np.exp(b + 1.96 * se), p=r.pvalues[v],
                       rr_base=np.nan, rr_base_lo=np.nan, rr_base_hi=np.nan, dispersion=disp,
                       rr_cross=None if cr is None else cr["rr"], rr_cross_lo=None if cr is None else cr["rr_lo"],
                       rr_cross_hi=None if cr is None else cr["rr_hi"])
            if extra:
                bb, sb = r.params[f"base_{v}"], r.bse[f"base_{v}"]
                row.update(rr_base=np.exp(bb), rr_base_lo=np.exp(bb - 1.96 * sb), rr_base_hi=np.exp(bb + 1.96 * sb))
            rows.append(row)
    print(f"{site}: {int(keep.sum())} municipalities, deaths {int(o1[keep].sum()):,} -> {int(o2[keep].sum()):,}, "
          f"Pearson dispersion of the null model {disp:.2f}", file=sys.stderr)

res = pd.DataFrame(rows)
res["q_bh"] = np.nan
for model, g in res.groupby("model"):
    res.loc[g.index, "q_bh"] = multipletests(g["p"], method="fdr_bh")[1]
res = res[["site", "exposure", "label", "domain", "model", "n", "deaths_p1", "deaths_p2", "rr", "rr_lo", "rr_hi", "p",
           "q_bh", "rr_base", "rr_base_lo", "rr_base_hi", "dispersion", "rr_cross", "rr_cross_lo", "rr_cross_hi"]]
res.to_csv(sm.output.table, sep="\t", index=False, float_format="%.5g")
pd.DataFrame(stab).to_csv(sm.output.exposures, sep="\t", index=False, float_format="%.5g")
alpha, min_rr = float(sm.config["exposome"]["alpha"]), float(sm.config["exwas"]["mark_min_rr"])
for model, g in res.groupby("model"):
    marked = (g["q_bh"] < alpha) & (np.abs(np.log(g["rr"])) >= np.log(min_rr))
    both = g.dropna(subset=["rr_cross"])
    print(f"{model}: q < {alpha} {int((g['q_bh'] < alpha).sum())} of {len(g)}; marked {int(marked.sum())}; same "
          f"direction as the cross-sectional ExWAS "
          f"{np.mean(np.sign(np.log(both['rr'])) == np.sign(np.log(both['rr_cross']))):.0%}; r(log RR) "
          f"{np.corrcoef(np.log(both['rr']), np.log(both['rr_cross']))[0, 1]:.2f}", file=sys.stderr)
