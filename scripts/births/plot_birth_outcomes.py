"""Figures of the live-birth outcomes (Snakemake script; tables from scripts/births/birth_outcomes.py).

- birth_outcome_map (indicators of config `births.map_main`) and birth_outcome_map_more (the other indicators):
  quintiles of the maternal-age-standardised empirical-Bayes O/E per municipality, rows = periods
  (scripts/outcomes/ratio_maps.py); class table to results/births/birth_outcome_quintiles.tsv;
- birth_indicators_trend: yearly % (or per 10,000 births for the anomaly groups), Brazil and regions; dotted lines at
  2011 (new birth certificate: gestational age from weeks) and 2015 (Zika microcephaly epidemic).
"""
import os
import sys

import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
for sub in ("mortality", "geo", "exposome", "outcomes"):
    sys.path.insert(0, os.path.join(sm.scriptdir, "..", sub))
import plot_style as ps  # noqa: E402
import mesh as mesh_mod  # noqa: E402
import ratio_maps as rm  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

ps.apply()
cfg = sm.config["births"]
ind = cfg["indicators"]
oe = pd.read_csv(sm.input.observed_expected, sep="\t", dtype={"mun": str})
summ = pd.read_csv(sm.input.summary, sep="\t").set_index(["period", "indicator"])
yr = pd.read_csv(sm.input.by_year, sep="\t")
regions = pd.read_csv(sm.input.regions, sep="\t", dtype={"uf": str}).set_index("uf")["region"]
mesh = mesh_mod.load_mesh(sm.input.municipalities, sm.input.states)
periods = [f"{a}-{b}" for a, b in cfg["periods"]]
main = list(cfg["map_main"])
more = [k for k in ind if k not in main]
titles = {k: v["label"] for k, v in ind.items()}
subtitles = {k: (f"births with {', '.join(v['codes'])} among all live births" if "codes" in v
                 else f"{v['numerator'].replace('_', ' ')} among births with known {v['denominator'].replace('_known', '')}"
                 .replace("births with known births", "all live births")) for k, v in ind.items()}


def note(per, name):
    s = summ.loc[(per, name)]
    value = f"{s.pct:.2f}%" if s.pct >= 1 else f"{s.per_10000:.1f} per 10,000"
    return f"{int(s.numerator):,} of {int(s.denominator):,} births ({value})"


CAPTION = ("SINASC live births by municipality of the mother's residence. Expected = the municipality's births by "
           "mother's 5-year age group x the national proportion of that age group in the period, so O/E 1 = the "
           "national level of that period for that maternal age structure. Classes = quintiles of the O/E shrunk "
           "towards 1 by Poisson-gamma empirical Bayes (small municipalities move most), computed separately for "
           "each map. Region values: observed / expected summed over the region (not smoothed). Registration of "
           "congenital anomalies is incomplete and improves over time; the 2011 birth certificate changed the "
           "recording of gestational age.")
LEGEND = "Quintile of the empirical-Bayes O/E within each indicator and period (cut points under each map)"
classes = []
# <figure name="birth_outcome_map">
classes.append(rm.ratio_map_figure(
    plt, oe, "indicator", main, periods, mesh, regions, titles, subtitles, note,
    "Live-birth outcomes above or below the level expected for the mother's age, by period", CAPTION, LEGEND,
    sm.output.map_main))
# </figure>
# <figure name="birth_outcome_map_more">
classes.append(rm.ratio_map_figure(
    plt, oe, "indicator", more, periods, mesh, regions, titles, subtitles, note,
    "Congenital anomaly groups above or below the level expected for the mother's age, by period", CAPTION, LEGEND,
    sm.output.map_more))
# </figure>
pd.concat(classes).to_csv(sm.output.quintiles, sep="\t", index=False, float_format="%.6g")

# <figure name="birth_indicators_trend">
yr["value"] = [p if "codes" not in ind[i] else 100 * p for p, i in zip(yr["pct"], yr["indicator"])]
trend_titles = {k: v["label"] + (" — per 10,000 births" if "codes" in v else " — %") for k, v in ind.items()}
rm.trend_figure(plt, yr.rename(columns={}), "indicator", list(ind), trend_titles, "% or per 10,000",
                "Live-birth indicators by year, Brazil and regions",
                "SINASC, municipality of residence (mesh municipalities) · % of births with a known value; anomaly "
                "groups per 10,000 live births · dotted: 2011 new birth certificate, 2015 Zika epidemic",
                sm.output.trend, marks=(2011, 2015))
# </figure>
