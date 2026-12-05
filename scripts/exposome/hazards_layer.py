"""Hazards layer of the municipal exposome: disasters and drought (Snakemake script).

Per municipality (data/municipality_coordinates.tsv) and census year (params `years`):
- disasters_drought / _hydrological / _meteorological: mean annual number of disaster records of the group over the
  years within +- config `disasters.window` of the census year (data/municipality_disasters.tsv; no record = 0);
- disaster_displaced: mean annual people made homeless or displaced per 1,000 inhabitants (population of the census
  year from data/population_municipality_sex_age.tsv.gz).
- spei12, severe_drought_months: means over the years within +- config `climate.window` of the census year of the
  annual SPEI-12 summaries (data/municipality_spei.tsv; scripts/climate/spei_by_municipality.py).
- tx90p_days, hot_days: means over the same climate window of the annual hot-day counts (data/municipality_heat.tsv;
  scripts/climate/heat_by_municipality.py).
Records rise over time with better reporting (S2iD from 2012): levels are not comparable between census years.

Outputs results/layer_hazards.tsv (mun, year, variables) and results/layer_hazards_variables.tsv.
"""
import sys

import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.scriptdir)
from layer_summary import summarise  # noqa: E402

cfg = sm.config["disasters"]
years = [int(y) for y in sm.params.years]
muns = pd.Index(sorted(pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str})["mun"]), name="mun")
layer = pd.DataFrame(index=pd.MultiIndex.from_product([muns, years], names=["mun", "year"]))
meta = []
dis = pd.read_csv(sm.input.disasters, sep="\t", dtype={"mun": str})
pop = pd.read_csv(sm.input.population, sep="\t", dtype={"mun": str}, usecols=["mun", "year", "population"])
pop = pop[pop["year"].isin(years)].groupby(["mun", "year"])["population"].sum()
w = int(cfg["window"])
src = "Atlas Digital de Desastres no Brasil (MIDR/Sedec, S2iD), consolidated 2026-08-06"
labels = {k: v["label"] for k, v in cfg["groups"].items()}
labels["displaced"] = "People homeless or displaced by disasters per 1,000 inhabitants per year"
for y in years:
    span = list(range(y - w, y + w + 1))
    if max(span) > dis["year"].max() or min(span) < 1991:
        raise ValueError(f"disasters: window {span[0]}-{span[-1]} outside the data")
    sub = dis[dis["year"].isin(span)]
    for var, label in labels.items():
        total = sub[sub["variable"] == var].groupby("mun")["value"].sum().reindex(muns, fill_value=0)
        mean = total / len(span)
        name = var
        if var == "displaced":
            mean = 1000 * mean / pop.xs(y, level="year").reindex(muns)
            name = "disaster_displaced"
        layer.loc[pd.MultiIndex.from_product([muns, [y]]), name] = mean.to_numpy()
        meta.append(dict(variable=name, domain="Disasters", label=label, year=y, source=src,
                         note=f"Mean of {span[0]}-{span[-1]}; all records (registered or federally recognised); "
                              "reporting improved over time (S2iD from 2012)"))
    print(f"{y}: records in window {sub[sub['variable'] == 'disasters_all']['value'].sum():,.0f}", file=sys.stderr)

spei = pd.read_csv(sm.input.spei, sep="\t", dtype={"mun": str})
cw = int(sm.config["climate"]["window"])
spei_labels = {"spei12": "SPEI-12, mean (negative = drier than the 1991-2020 normal)",
               "severe_drought_months": "Months per year in severe or extreme drought (SPEI-12 <= -1.5)"}
for y in years:
    span = list(range(y - cw, y + cw + 1))
    if set(span) - set(spei["year"]):
        raise ValueError(f"SPEI: years {sorted(set(span) - set(spei['year']))} missing for {y}")
    m = spei[spei["year"].isin(span)].groupby("mun")[list(spei_labels)].mean().reindex(muns)
    for name, label in spei_labels.items():
        layer.loc[pd.MultiIndex.from_product([muns, [y]]), name] = m[name].to_numpy()
        meta.append(dict(variable=name, domain="Drought", label=label, year=y,
                         source="BR-DWGD v3.2.4 monthly rainfall and ETo (Xavier et al.); SPEI (Vicente-Serrano et al. 2010)",
                         note=f"Mean of {span[0]}-{span[-1]}; reference period {sm.config['climate']['normal'][0]}-"
                              f"{sm.config['climate']['normal'][1]}; water balance of the municipal area mean"))

hd = pd.read_csv(sm.input.heat, sep="\t", dtype={"mun": str})
hc = sm.config["climate"]["heat"]
heat_labels = {"tx90p_days": f"Days per year with maximum temperature above the calendar-day {hc['percentile']}th "
                             f"percentile of 1991-2020 (TX90p)",
               "hot_days": f"Days per year with maximum temperature above {hc['hot_threshold']} °C"}


def tx_note(v):
    n = int((v > 150).sum())
    ufs = ", ".join(v[v > 150].index.str[:2].value_counts().index[:4])
    return ("; threshold from 1991-2020, 5-day window; where day-to-day variability is low the count reacts strongly "
            "to warming and to breaks in the gridded station input" + (f" ({n} municipalities > 150 days/yr, UF codes "
                                                                        f"{ufs})" if n else ""))


for y in years:
    span = list(range(y - cw, y + cw + 1))
    if set(span) - set(hd["year"]):
        raise ValueError(f"heat: years {sorted(set(span) - set(hd['year']))} missing for {y}")
    m = hd[hd["year"].isin(span)].groupby("mun")[list(heat_labels)].mean().reindex(muns)
    for name, label in heat_labels.items():
        layer.loc[pd.MultiIndex.from_product([muns, [y]]), name] = m[name].to_numpy()
        meta.append(dict(variable=name, domain="Heat", label=label, year=y,
                         source="BR-DWGD v3.2.4 daily maximum temperature (Xavier et al.)",
                         note=f"Mean of {span[0]}-{span[-1]}; municipal area-mean daily series"
                              + (tx_note(m["tx90p_days"]) if name == "tx90p_days" else "")))

meta = summarise(layer, pd.DataFrame(meta), years)
layer.reset_index().to_csv(sm.output.layer, sep="\t", index=False, float_format="%.4g")
meta.to_csv(sm.output.variables, sep="\t", index=False, float_format="%.4g")
with pd.option_context("display.width", 200, "display.max_columns", 20):
    print(meta.drop(columns=["label", "source", "note", "domain"]).to_string(index=False), file=sys.stderr)
