"""Outcome source of a Snakemake rule: SIM deaths or SIH/SUS admissions (shared by the scripts of scripts/outcomes/).

User request 2026-12-06: every analysis of the deaths is also run on the SUS admissions and vice versa, with the same
scripts. A rule passes `params.source` ("deaths" by default). load() returns config `outcomes` (definitions, method
settings) with, for admissions, the keys of config `admissions` merged over it (periods, years, adjuster...), plus
`source` and `text` (wording for figures and logs).

The scripts work internally with the death vocabulary (count column `deaths`, ratio `smr`); for admissions the tables are
read with `admissions` -> `deaths`, `sar` -> `smr`, `all_cause_oe` -> `ill_defined` (from_source) and written back with
the reverse renaming (to_source), so admission files say admissions / SAR (standardised admission ratio) / all-cause O/E
(the adjuster that takes the place of the % ill-defined deaths). The registration adjuster table is read by
read_adjuster() as num / den: deaths = ill-defined deaths / all deaths (x 100 = % ill-defined); admissions = all-cause
admissions observed / expected (x 100 = all-cause O/E in %, access to and dependence on SUS hospitals).
"""
import copy
import re

import pandas as pd

TEXT = {
    "deaths": dict(
        unit="deaths", event="death", noun="mortality", Noun="Mortality", ratio="SMR",
        ratio_long="standardised mortality ratio", rate="death rate", system="SIM",
        data="SIM deaths by municipality of residence",
        main="underlying cause", mention="any line of the certificate",
        adjuster="% of all deaths with an ill-defined cause (R00-R99)", adjuster_short="% ill-defined",
        adjuster_change="the change in % ill-defined causes"),
    "admissions": dict(
        unit="admissions", event="admission", noun="SUS hospital admissions", Noun="SUS hospital admissions",
        ratio="SAR", ratio_long="standardised admission ratio", rate="admission rate", system="SIH/SUS",
        data="SIH/SUS type 1 admissions (competence year) by municipality of residence",
        main="main diagnosis", mention="the main or a secondary diagnosis",
        adjuster="all-cause SUS admissions observed / expected (%)", adjuster_short="all-cause SUS admission O/E",
        adjuster_change="the change in the all-cause SUS admission O/E"),
}


REPLACE = {"pairs"}   # data dicts replaced whole, not merged (e.g. gradient period -> census year pairs)


def merge(base, over):
    for k, v in over.items():
        if isinstance(v, dict) and isinstance(base.get(k), dict) and k not in REPLACE:
            merge(base[k], v)
        else:
            base[k] = copy.deepcopy(v)
    return base


def load(sm):
    source = getattr(sm.params, "source", "deaths") if hasattr(sm, "params") else "deaths"
    cfg = copy.deepcopy(sm.config["outcomes"])
    if source != "deaths":
        merge(cfg, {k: v for k, v in sm.config[source].items() if k != "definitions"})
    cfg.setdefault("adjuster", "ill_defined" if source == "deaths" else "all_cause")
    # A rule may replace the outcome list (params.definitions; the control outcomes of `outcomes.negative_controls`).
    defs = getattr(sm.params, "definitions", None) if hasattr(sm, "params") else None
    if defs:
        cfg["definitions"] = copy.deepcopy(dict(defs))
    cfg["source"] = source
    cfg["text"] = TEXT[source]
    return cfg


def _swap(name, a, b):
    return re.sub(a, b, name)


def to_source(df, cfg):
    """Internal (death) column names -> the source's names."""
    if cfg["source"] == "deaths":
        return df
    return df.rename(columns=lambda c: _swap(_swap(_swap(c, "deaths", "admissions"), "smr", "sar"), "ill_defined",
                                              "all_cause_oe"))


def from_source(df, cfg):
    """The source's column names -> internal (death) names."""
    if cfg["source"] == "deaths":
        return df
    return df.rename(columns=lambda c: _swap(_swap(_swap(c, "admissions", "deaths"), "sar", "smr"), "all_cause_oe",
                                              "ill_defined"))


def read(path, cfg, **kw):
    return from_source(pd.read_csv(path, sep="\t", **kw), cfg)


def write(df, path, cfg, **kw):
    to_source(df, cfg).to_csv(path, sep="\t", index=False, **kw)


ADJUSTER_COLUMNS = {"ill_defined": ("deaths_ill_defined", "deaths_all"),
                    "all_cause": ("admissions_all_cause", "expected_all_cause")}


def read_adjuster(path):
    """Registration adjuster table -> year, mun, num, den (either layout)."""
    t = pd.read_csv(path, sep="\t", dtype={"mun": str})
    for num, den in ADJUSTER_COLUMNS.values():
        if num in t.columns:
            return t.rename(columns={num: "num", den: "den"})
    raise ValueError(f"{path}: no adjuster columns")


def stem(name, cfg):
    """File stem of an output of the source: death stems as they are; admissions_<stem without outcome_>."""
    return name if cfg["source"] == "deaths" else "admissions_" + re.sub(r"^outcome_", "", name)
