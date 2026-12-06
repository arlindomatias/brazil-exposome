"""Figures of the SUS admissions of the neurological outcomes (Snakemake script; tables from
scripts/hospital/admissions_outcomes.py).

- admissions_map, admissions_map_more, admissions_map_comparators (outcome split of config `outcomes.smr_maps`,
  passed as params.maps): quintiles of the sex x age standardised empirical-Bayes O/E of admissions per municipality, rows =
  periods of config `admissions.periods`, columns = outcomes (scripts/outcomes/ratio_maps.py); classes to
  results/<group>/admissions_quintiles.tsv;
- admissions_asr_trend: yearly Segi age-standardised admission rate per 100,000 (log scale), Brazil and regions;
  dotted line at 2020 (COVID-19: elective admissions fell).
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
cfg = sm.config["admissions"]
defs = cfg["definitions"]
oe = pd.read_csv(sm.input.observed_expected, sep="\t", dtype={"mun": str})
summ = pd.read_csv(sm.input.summary, sep="\t").set_index(["period", "outcome"])
asr = pd.read_csv(sm.input.asr, sep="\t")
regions = pd.read_csv(sm.input.regions, sep="\t", dtype={"uf": str}).set_index("uf")["region"]
mesh = mesh_mod.load_mesh(sm.input.municipalities, sm.input.states)
periods = [f"{a}-{b}" for a, b in cfg["periods"]]
titles = {k: v["label"] for k, v in defs.items()}
subtitles = {k: "main diagnosis " + ", ".join(v["codes"]) for k, v in defs.items()}


def note(per, name):
    s = summ.loc[(per, name)]
    return (f"{int(s.admissions_used):,} admissions · in-hospital mortality {s.in_hospital_mortality_pct:.1f}%")


CAPTION = ("SIH/SUS reduced AIH files (type 1 admissions, competence year), municipality of residence, main diagnosis. "
           "Expected admissions from the national rates by sex and 5-year age group (80+ open) of each period x the "
           "POPSVS person-years. Only SUS-financed admissions: the ratio mixes disease frequency, access to hospitals "
           "and dependence on SUS (lower where private health plans are common). Classes = quintiles of the O/E shrunk "
           "towards 1 by Poisson-gamma empirical Bayes, computed separately for each map. Region values: observed / "
           "expected summed over the region (not smoothed).")
LEGEND = "Quintile of the empirical-Bayes O/E within each outcome and period (cut points under each map)"
TITLES = {"admissions_map": "SUS hospital admissions above or below the age- and sex-expected level, by period",
          "admissions_map_more": "SUS admissions of more neurodegenerative causes, by period",
          "admissions_map_comparators": "SUS admissions of non-degenerative neurological comparators, by period"}
paths = {os.path.splitext(os.path.basename(p))[0]: p for p in sm.output.maps}
classes = []


def figure(stem):
    classes.append(rm.ratio_map_figure(plt, oe, "outcome", sm.params.maps[stem], periods, mesh, regions, titles,
                                       subtitles, note, TITLES[stem], CAPTION, LEGEND, paths[stem]))


# <figure name="admissions_map">
figure("admissions_map")
# </figure>

# <figure name="admissions_map_more">
figure("admissions_map_more")
# </figure>

# <figure name="admissions_map_comparators">
figure("admissions_map_comparators")
# </figure>

pd.concat(classes).to_csv(sm.output.quintiles, sep="\t", index=False, float_format="%.6g")

# <figure name="admissions_asr_trend">
rm.trend_figure(plt, asr.assign(value=asr["asr"]), "outcome", list(defs), titles, "ASR per 100,000",
                "SUS hospital admissions by main diagnosis, age-standardised rates, Brazil and regions",
                "Segi–Doll world standard · log scale · SIH/SUS type 1 admissions by competence year · dotted: 2020 "
                "(COVID-19)", sm.output.trend, log=True, marks=(2020,))
# </figure>
