"""Data of the change ExWAS for the follow-up analyses (non-linearity, variance explained).

Reproduces the design of scripts/outcomes/exwas_outcomes_change.py (kept unchanged so its outputs stay as they are):
per outcome, municipalities with O1 + O2 > 0, a defined adjuster change and expected > 0 in both periods; response
O2 out of O1 + O2, offset log(E2 / E1); adjuster change (z) and state fixed effects; exposures = mapped variables of
the exposome label(s) with coverage >= `min_coverage`, log1p when |skew| > `skew_log` and min >= 0, z-scored.
Inputs (snakemake): observed_expected, registry, exposome, coordinates; params.source / params.definitions as in
scripts/outcomes/source.py.
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import skew

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "exposome"))
sys.path.insert(0, HERE)
from map_variables import map_variables  # noqa: E402
import source as src  # noqa: E402


def z(x):
    return (x - x.mean()) / x.std()


def load(sm):
    """Return (cfg, outcomes, exposures, info): outcomes = {name: DataFrame indexed by mun with y2, n, off, adj, uf},
    exposures = {variable: (z values over all municipalities, raw values, transform)}, info = (labels, groups)."""
    cfg = src.load(sm)
    ecfg, ccfg = cfg["exwas"], cfg["change"]
    (p1a, p1b), (p2a, p2b) = [(int(a), int(b)) for a, b in ccfg["periods"]]
    P1, P2 = f"{p1a}-{p1b}", f"{p2a}-{p2b}"
    mapped, group_of, short = map_variables(sm.config)
    muns = pd.Index(pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str})["mun"])
    uf = pd.Series(muns.str[:2], index=muns)
    oe = pd.read_csv(sm.input.observed_expected, sep="\t", dtype={"mun": str}).rename(columns={"sar_eb": "smr_eb"})
    reg = pd.read_csv(sm.input.registry, sep="\t", dtype={"mun": str}).rename(
        columns={"deaths_all": "den", "deaths_ill_defined": "num", "admissions_all_cause": "num",
                 "expected_all_cause": "den"})

    def pct(a, b):
        r = reg[reg["year"].between(a, b)].groupby("mun")[["den", "num"]].sum().reindex(muns)
        return 100 * r["num"] / r["den"].where(r["den"] > 0)

    d_adj = pct(p2a, p2b) - pct(p1a, p1b)
    outcomes = {}
    for name in cfg["definitions"]:
        a = oe[(oe["outcome"] == name) & (oe["period"] == P1)].set_index("mun").reindex(muns)
        b = oe[(oe["outcome"] == name) & (oe["period"] == P2)].set_index("mun").reindex(muns)
        n12 = a["observed"] + b["observed"]
        ok = (n12 > 0) & d_adj.notna() & (a["expected"] > 0) & (b["expected"] > 0)
        idx = muns[ok]
        outcomes[name] = pd.DataFrame({"y2": b.loc[idx, "observed"], "n": n12[idx],
                                       "off": np.log(b.loc[idx, "expected"] / a.loc[idx, "expected"]),
                                       "adj": d_adj[idx], "uf": uf[idx]})
    long = pd.read_csv(sm.input.exposome, sep="\t", dtype={"mun": str, "year": str})
    year = str(ecfg["exposome_years"][0])
    wide = long[long["year"] == year].pivot(index="mun", columns="variable", values="value").reindex(muns)
    cover = wide.notna().mean()
    exposures = {}
    for v in [v for v in mapped if v in wide.columns and cover[v] >= float(ecfg["min_coverage"])]:
        raw = wide[v].astype(float)
        x, tr = raw, "z"
        okv = raw.dropna()
        if abs(skew(okv)) > float(ecfg["skew_log"]) and okv.min() >= 0:
            x, tr = np.log1p(raw), "log1p, z"
        if x.std() > 0:
            exposures[v] = (z(x), raw, tr)
    return cfg, outcomes, exposures, (short, group_of)
