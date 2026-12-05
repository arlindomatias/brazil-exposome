"""Nutrition layer of the municipal exposome: adult obesity from SISVAN (Snakemake script).

Per municipality (data/municipality_coordinates.tsv) and census year of config `sisvan.years` (others empty), from
data/municipality_sisvan.tsv (one assessment per adult per year, scripts/nutrition/sisvan_by_municipality.py):
- obesity_adults: % of the adults (20-59, not pregnant) assessed in SISVAN with BMI >= 30;
- sisvan_coverage_adults: adults assessed / resident population aged `sisvan.ages` (data/population_municipality_
  sex_age.tsv.gz, both sexes) x 100. SISVAN assesses mainly primary-care users and the families of the cash-transfer
  programme (Bolsa Família / Auxílio Brasil), so the prevalence describes that population, not all adults; the
  coverage shows how selective the sample is. Municipalities with fewer than `min_assessed` adults assessed: obesity
  left empty.

Outputs results/layer_nutrition.tsv and results/layer_nutrition_variables.tsv (scripts/exposome/layer_summary.py).
"""
import sys

import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.scriptdir)
from layer_summary import summarise  # noqa: E402

cfg = sm.config["sisvan"]
years = [int(y) for y in sm.params.years]
muns = pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str})["mun"].sort_values()
sv = pd.read_csv(sm.input.sisvan, sep="\t", dtype={"mun": str})
pop = pd.read_csv(sm.input.population, sep="\t", dtype={"mun": str})
a0, a1 = [int(v) for v in cfg["ages"]]
adults = pop[(pop["age_group"] >= a0) & (pop["age_group"] + 4 <= a1)].groupby(["mun", "year"])["population"].sum()
min_n = int(cfg["min_assessed"])
layer = pd.DataFrame(index=pd.MultiIndex.from_product([muns, years], names=["mun", "year"]))
labels = {"obesity_adults": "Obesity (BMI >= 30) among adults 20-59 assessed in SISVAN (%)",
          "sisvan_coverage_adults": "Adults 20-59 assessed in SISVAN (% of the resident population of that age)"}
meta = []
src = "SISVAN individual nutritional-status records (OpenDataSUS)"
for y in years:
    if y in [int(v) for v in cfg["years"]]:
        s = sv[sv["year"] == y].set_index("mun").reindex(muns).fillna(0)
        n = s["adults_assessed"]
        ob = (100 * s["adults_obese"] / n).where(n >= min_n)
        cov = 100 * n / adults.xs(y, level="year").reindex(muns)
        layer.loc[pd.MultiIndex.from_product([muns, [y]]), "obesity_adults"] = ob.to_numpy()
        layer.loc[pd.MultiIndex.from_product([muns, [y]]), "sisvan_coverage_adults"] = cov.to_numpy()
        print(f"{y}: Brazil obesity {100 * s['adults_obese'].sum() / n.sum():.1f}% of {int(n.sum()):,} adults; "
              f"coverage {100 * n.sum() / adults.xs(y, level='year').sum():.1f}%; {(n < min_n).sum()} municipalities "
              f"with < {min_n} adults assessed", file=sys.stderr)
        notes = {"obesity_adults": f"Year {y}; last assessment per person; pregnant women and BMI outside "
                                   f"[{cfg['bmi_min']}, {cfg['bmi_max']}) excluded; empty when < {min_n} adults "
                                   f"assessed; SISVAN population (primary care, cash-transfer families), not all adults",
                 "sisvan_coverage_adults": f"Year {y}; denominator POPSVS {y}, ages {a0}-{a1}"}
        for name in labels:
            meta.append(dict(variable=name, domain="Nutrition", label=labels[name], year=y, source=src,
                             note=notes[name]))
    else:
        for name in labels:
            meta.append(dict(variable=name, domain="Nutrition", label=labels[name], year=y, source="",
                             note=f"SISVAN used for the census years {cfg['years']} only"))
layer = layer[list(labels)]
meta = summarise(layer, pd.DataFrame(meta), years)
layer.reset_index().to_csv(sm.output.layer, sep="\t", index=False, float_format="%.4g")
meta.to_csv(sm.output.variables, sep="\t", index=False, float_format="%.4g")
with pd.option_context("display.width", 200, "display.max_columns", 20):
    print(meta.drop(columns=["label", "source", "note", "domain"]).to_string(index=False), file=sys.stderr)
