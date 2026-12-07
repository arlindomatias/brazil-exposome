"""Change ExWAS of the deaths adjusted for diagnosis and certification indicators (Snakemake script).

User request 2026-12-06 ("analise os novos dados"). The socioeconomic RRs of the change of dementia / Alzheimer deaths
could reflect diagnosis catching up in poorer places. Two municipal indicators that do not come from the cause of death
are added to the change model (scripts/outcomes/change_design.py: binomial O2 / (O1 + O2), offset log(E2 / E1),
adjuster change, state fixed effects, SE clustered by state):
- certificate: change between the change periods in % of all deaths at ages >= `certificate_min_age` that occurred in
  hospital and that had medical assistance (data/.../certificate_municipality.tsv);
- treatment: log EB ratio of CEAF treated person-years of the same outcome in the two CEAF periods
  (data/.../ceaf_observed_expected.tsv; diagnosed and treated disease, independent of the certificate).
Models: base (= the published change ExWAS), + certificate, + treatment, + both; each covariate z-scored over the
municipalities of the model. Outcomes: `outcomes.diagnosis.adjust_outcomes` that have a CEAF series.
Municipalities missing a covariate are dropped from every model of the outcome (same sample for the comparison).

Outputs: results/neurodegenerative_diseases/exwas_change_diagnosis.tsv (outcome, model, exposure, label, n, rr, rr_lo,
rr_hi, p, q_bh (BH within outcome x model), marked), exwas_change_diagnosis_covariates.tsv (outcome, model, covariate,
rr per SD, CI, p), exwas_change_diagnosis_summary.tsv (outcome, model, marked, median ratio of log RR to the base
model over the exposures marked in the base model) and plots/.../exwas_change_diagnosis.png.
"""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as smapi
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, os.path.join(sm.scriptdir))
sys.path.insert(0, str(Path(sm.input.style).parent))
import change_design as cd  # noqa: E402
import plot_style as ps  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

cfg, outcomes, exposures, (short, group_of) = cd.load(sm)
dcfg, ecfg = cfg["diagnosis"], cfg["exwas"]
P1, P2 = [f"{a}-{b}" for a, b in cfg["change"]["periods"]]
C1, C2 = [f"{a}-{b}" for a, b in dcfg["ceaf_periods"]]

cert = pd.read_csv(sm.input.certificate, sep="\t", dtype={"mun": str})
cw = cert.pivot(index="mun", columns="period", values=["hospital", "assisted"])
cert_cov = pd.DataFrame({"hospital_change": cw[("hospital", P2)] - cw[("hospital", P1)],
                         "assisted_change": cw[("assisted", P2)] - cw[("assisted", P1)]})
ceaf = pd.read_csv(sm.input.ceaf, sep="\t", dtype={"mun": str})
ceaf = ceaf[ceaf["source"] == "ceaf"]
MODELS = {"base": [], "certificate": ["hospital_change", "assisted_change"],
          "treatment": ["ceaf_initial", "ceaf_final"]}
MODELS["both"] = MODELS["certificate"] + MODELS["treatment"]

rows, crow = [], []
for o in [x for x in dcfg["adjust_outcomes"] if x in outcomes]:
    t = ceaf[ceaf["outcome"] == o].pivot(index="mun", columns="period", values="ratio_eb")
    if t.empty:
        print(f"{o}: no CEAF series, skipped", file=sys.stderr)
        continue
    cov = cert_cov.join(pd.DataFrame({"ceaf_initial": np.log(t[C1]), "ceaf_final": np.log(t[C2])}), how="outer")
    d0 = outcomes[o].join(cov, how="left")
    d0 = d0.dropna(subset=MODELS["both"])
    print(f"{o}: {len(outcomes[o])} municipalities in the change model, {len(d0)} with every covariate",
          file=sys.stderr)
    for mname, covs in MODELS.items():
        C = pd.concat([cd.z(d0[v]).rename(v) for v in covs], axis=1) if covs else pd.DataFrame(index=d0.index)
        base = pd.concat([pd.Series(1.0, index=d0.index, name="const"), cd.z(d0["adj"]).rename("adj"), C,
                          pd.get_dummies(d0["uf"], prefix="uf", drop_first=True, dtype=float)], axis=1)
        Y = np.column_stack([d0["y2"], d0["n"] - d0["y2"]])
        groups = pd.factorize(d0["uf"])[0]
        start = None
        try:   # covariates alone
            r0 = smapi.GLM(Y, base, family=smapi.families.Binomial(), offset=d0["off"].to_numpy()).fit(
                cov_type="cluster", cov_kwds={"groups": groups}, maxiter=200)
            start = r0.params
            for v in covs:
                b, se = r0.params[v], r0.bse[v]
                crow.append(dict(outcome=o, model=mname, covariate=v, rr=np.exp(b), rr_lo=np.exp(b - 1.96 * se),
                                 rr_hi=np.exp(b + 1.96 * se), p=r0.pvalues[v]))
        except (np.linalg.LinAlgError, ValueError) as err:
            print(f"{o} {mname}: {err}", file=sys.stderr)
        for e, (zx, _, _) in exposures.items():
            x = zx.reindex(d0.index)
            ok = x.notna()
            X = base[ok].assign(exposure=x[ok])
            sp = None if start is None else np.append(start.to_numpy(), 0.0)
            try:
                r = smapi.GLM(Y[ok.to_numpy()], X, family=smapi.families.Binomial(),
                              offset=d0.loc[ok, "off"].to_numpy()).fit(
                    cov_type="cluster", cov_kwds={"groups": groups[ok.to_numpy()]}, maxiter=200, start_params=sp)
            except (np.linalg.LinAlgError, ValueError) as err:
                print(f"{o} {mname} {e}: {err}", file=sys.stderr)
                continue
            b, se = r.params["exposure"], r.bse["exposure"]
            rows.append(dict(outcome=o, model=mname, exposure=e, label=short.get(e, e), n=int(ok.sum()), rr=np.exp(b),
                             rr_lo=np.exp(b - 1.96 * se), rr_hi=np.exp(b + 1.96 * se),
                             p=2 * norm.sf(abs(b / se))))
res = pd.DataFrame(rows)
for _, g in res.groupby(["outcome", "model"]):
    res.loc[g.index, "q_bh"] = multipletests(g["p"], method="fdr_bh")[1]
thr = float(ecfg["mark_min_rr"])
res["marked"] = (res["q_bh"] < float(ecfg["alpha"])) & ((res["rr"] >= thr) | (res["rr"] <= 1 / thr))
res.to_csv(sm.output.table, sep="\t", index=False, float_format="%.5g")
covs = pd.DataFrame(crow)
covs.to_csv(sm.output.covariates, sep="\t", index=False, float_format="%.5g")

srow = []
for o, g in res.groupby("outcome"):
    b = g[g["model"] == "base"].set_index("exposure")
    mk = b.index[b["marked"]]
    for mname, h in g.groupby("model", sort=False):
        h = h.set_index("exposure")
        ratio = (np.log(h.loc[mk, "rr"]) / np.log(b.loc[mk, "rr"])).median() if len(mk) else np.nan
        srow.append(dict(outcome=o, model=mname, n=int(h["n"].max()), marked=int(h["marked"].sum()),
                         base_marked=len(mk), median_log_rr_ratio=ratio,
                         poverty_rr=h["rr"].get("poverty", np.nan), illiteracy_rr=h["rr"].get("illiteracy", np.nan)))
summ = pd.DataFrame(srow)
summ.to_csv(sm.output.summary, sep="\t", index=False, float_format="%.4g")
print(summ.to_string(), file=sys.stderr)
print(covs.to_string(), file=sys.stderr)

# <figure name="exwas_change_diagnosis">
ps.apply()
lab = {k: v["label"] for k, v in cfg["definitions"].items()}
outs = list(summ["outcome"].unique())
MCOL = {"base": "black", "certificate": ps.PALETTE[0], "treatment": ps.PALETTE[2], "both": ps.PALETTE[1]}
MLAB = {"base": "Published model", "certificate": "+ certificate (hospital, assistance)",
        "treatment": "+ CEAF treatment ratio", "both": "+ both"}
sel = res[(res["model"] == "base") & res["marked"]].groupby("exposure")["rr"].apply(lambda r: np.abs(np.log(r)).max())
sel = list(sel.sort_values(ascending=False).head(12).index)
XTICKS = [0.5, 0.6, 0.7, 0.8, 1, 1.25, 1.5, 1.75, 2]
shown = res[res["exposure"].isin(sel) & res["outcome"].isin(outs) & res["model"].isin(MODELS)]
XLIM = (shown["rr_lo"].min() / 1.04, shown["rr_hi"].max() * 1.04)   # same range on every panel, from the plotted CIs
XTICKS = [v for v in XTICKS if XLIM[0] <= v <= XLIM[1]]
fig, axes = plt.subplots(1, len(outs), figsize=(4.6 * len(outs) + 2.4, 0.42 * len(sel) + 2.2), sharex=True, sharey=True,
                         squeeze=False)
for ax, o in zip(axes[0], outs):
    for k, m in enumerate(MODELS):
        t = res[(res["outcome"] == o) & (res["model"] == m)].set_index("exposure").reindex(sel)
        yy = np.arange(len(sel)) + (k - 1.5) * 0.18
        ax.errorbar(t["rr"], yy, xerr=[t["rr"] - t["rr_lo"], t["rr_hi"] - t["rr"]], fmt="o", ms=3.5,
                    color=MCOL[m], lw=1, label=MLAB[m])
    ax.axvline(1, color=ps.REFERENCE, lw=1)
    ax.set_xscale("log")
    ax.set_xticks(XTICKS, [f"{v:g}" for v in XTICKS])
    ax.set_xticks([], minor=True)
    ax.set_xlim(*XLIM)
    ax.set_yticks(range(len(sel)), [short.get(e, e) for e in sel])
    ax.invert_yaxis()
    ax.grid(axis="x", color=ps.GRID)
    ax.set_title(lab.get(o, o))
    ax.set_xlabel("RR of the change per SD")
# figure legend: a legend anchored outside an axes enters tight_layout and squeezed the panels to slivers
handles, labels = axes[0, 0].get_legend_handles_labels()
fig.legend(handles, labels, frameon=False, fontsize=9, loc="upper center", ncol=4)
fig.tight_layout(rect=(0, 0, 1, 0.94))
fig.savefig(sm.output.figure, dpi=ps.DPI, bbox_inches="tight")
# </figure>
