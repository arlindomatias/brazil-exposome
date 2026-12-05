"""Health-care supply layer of the municipal exposome (Snakemake script).

Per municipality (6-digit IBGE code, current division from data/municipality_coordinates.tsv) and census year, from
the CNES counts (data/municipality_health_supply_counts.tsv, July of the year; municipality where the establishment
is located) and the POPSVS population of the same year:
- hospital beds and SUS hospital beds per 1,000; ICU beds per 100,000; doctors and nurses per 1,000;
- Family Health Strategy coverage (%) = min(100, teams x `esf.people_per_team` / population x 100);
- CT, MRI scanners and mammographs per 100,000;
- straight-line distance (km, great circle between mesh centroids) to the nearest municipality with ICU beds, with
  a CT scanner and with a CACON/UNACON oncology centre (0 when the municipality has its own).
Census years without CNES (2000) are empty. A municipality without any record has count 0.
Screening (config `screening`, municipality of RESIDENCE, DATASUS TabNet SIA): SUS mammograms per woman aged 50-69
and Pap smears per woman aged 25-64 per year, mean over the years within +- `screening.window` of the census year
(exams / female population of the target ages, data/population_municipality_sex_age.tsv.gz); 2000 empty.
Vaccination (config `vaccination`, SI-PNI coverage files, data/municipality_vaccination.tsv): per vaccine, doses
applied / target population x 100 summed over the years within +- `vaccination.window` of the census year; the
variable is the mean over the vaccines (official coverage definition: place of vaccination, so it can exceed 100%).
Only the census years of `vaccination.years` (2010); others empty.

Outputs results/layer_health_supply.tsv (mun, year, variables) and results/layer_health_supply_variables.tsv
(dictionary, scripts/exposome/layer_summary.py).
"""
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.params.popdir)
from popsvs import read_popsvs_zip  # noqa: E402
sys.path.insert(0, sm.scriptdir)
from layer_summary import summarise  # noqa: E402

cfg = sm.config["health_supply"]
years = [int(y) for y in sm.params.years]
cnes_years = [int(y) for y in cfg["years"]]

coords = pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str}).set_index("mun").sort_index()
muns = coords.index
counts = pd.read_csv(sm.input.counts, sep="\t", dtype={"mun": str})
extra = sorted(set(counts["mun"]) - set(muns))
if extra:
    raise ValueError(f"CNES municipality codes outside the mesh: {extra[:10]}")

SOURCE = "DATASUS CNES, July {y} ({files})"
RATES = {  # variable: (count, per, label, CNES files)
    "hospital_beds": ("hospital_beds", 1e3, "Hospital beds per 1,000", "LT"),
    "hospital_beds_sus": ("hospital_beds_sus", 1e3, "SUS hospital beds per 1,000", "LT"),
    "icu_beds": ("icu_beds", 1e5, "ICU beds per 100,000", "LT"),
    "doctors": ("doctors", 1e3, "Doctors per 1,000", "PF"),
    "nurses": ("nurses", 1e3, "Nurses per 1,000", "PF"),
}
for name, g in cfg["equipment"].items():
    RATES[name] = (name, 1e5, g["label"], "EQ")
DISTANCES = {
    "distance_icu_km": ("icu_beds", "Distance to the nearest municipality with ICU beds (km)", "LT"),
    "distance_ct_km": ("ct_scanners", "Distance to the nearest municipality with a CT scanner (km)", "EQ"),
    "distance_oncology_km": ("oncology_centres", "Distance to the nearest CACON/UNACON oncology centre (km)", "HB"),
}
NOTES = {
    "doctors": "Distinct professionals per municipality (CBO 2231 or 225); one person working in two municipalities "
               "counts in both.",
    "nurses": "Distinct professionals per municipality (CBO 2235); one person working in two municipalities counts "
              "in both.",
    "esf_coverage": "Teams x {ppt} people / population, capped at 100% (Ministry of Health convention).",
    "distance": "Great-circle distance between mesh centroids; 0 when the municipality has the service.",
}

layer = pd.DataFrame(index=pd.MultiIndex.from_product([muns, years], names=["mun", "year"]))
lat, lon = np.radians(coords["lat"].to_numpy()), np.radians(coords["lon"].to_numpy())


def nearest_km(has):
    """Great-circle distance (km) from every municipality to the nearest one where `has` is True."""
    la, lo = lat[has], lon[has]
    out = np.empty(len(lat))
    for i in range(0, len(lat), 500):
        a, b = lat[i:i + 500, None], lon[i:i + 500, None]
        h = np.sin((la - a) / 2) ** 2 + np.cos(a) * np.cos(la) * np.sin((lo - b) / 2) ** 2
        out[i:i + 500] = (2 * 6371.0 * np.arcsin(np.sqrt(np.minimum(h, 1)))).min(axis=1)
    out[has] = 0.0
    return out


zips = dict(zip(cnes_years, sm.input.popsvs))
for y in cnes_years:
    raw = read_popsvs_zip(zips[y])
    pop = raw["POP"].astype(np.int64).groupby(raw["COD_MUN"].str[:6]).sum().reindex(muns)
    if pop.isna().any():
        raise ValueError(f"POPSVS {y}: {pop.isna().sum()} municipalities without population")
    c = counts[counts["year"] == y].pivot(index="mun", columns="variable", values="count").reindex(muns).fillna(0)
    idx = pd.MultiIndex.from_product([muns, [y]])
    for name, (col, per, _, _) in RATES.items():
        layer.loc[idx, name] = (c[col] / pop * per).to_numpy()
    teams = c["esf_teams"] * float(cfg["esf"]["people_per_team"])
    layer.loc[idx, "esf_coverage"] = np.minimum(100.0, teams / pop * 100).to_numpy()
    for name, (col, _, _) in DISTANCES.items():
        has = (c[col] > 0).to_numpy()
        layer.loc[idx, name] = nearest_km(has)
        print(f"{y} {name}: {has.sum()} municipalities with the service", file=sys.stderr)
    print(f"{y}: Brazil population {pop.sum():,}; ESF teams {c['esf_teams'].sum():,.0f} "
          f"(national coverage {min(100, teams.sum() / pop.sum() * 100):.1f}%)", file=sys.stderr)

meta = []
labels = {k: (v[2], v[3]) for k, v in RATES.items()}
labels["esf_coverage"] = ("Family Health Strategy coverage (%)", "EP")
labels.update({k: (v[1], v[2]) for k, v in DISTANCES.items()})
for name, (label, files) in labels.items():
    note = NOTES.get(name, NOTES["distance"] if name.startswith("distance") else "")
    note = note.format(ppt=cfg["esf"]["people_per_team"])
    for y in years:
        has = y in cnes_years
        meta.append(dict(variable=name, domain="Health-care supply", label=label, year=y,
                         source=SOURCE.format(y=y, files=files) if has else "",
                         note=note if has else "No CNES before August 2005."))
sc = sm.config["screening"]
popf = pd.read_csv(sm.input.population, sep="\t", dtype={"mun": str})
popf = popf[popf["sex"] == 2]
sw = int(sc["window"])
for name, e in sc["exams"].items():
    a0, a1 = e["ages"]
    women = popf[(popf["age_group"] >= a0) & (popf["age_group"] + 4 <= a1)].groupby(["mun", "year"])["population"].sum()
    for y in years:
        span = [v for v in range(y - sw, y + sw + 1)]
        if min(span) < int(sc["first_year"]):
            note = f"No municipal SIA by residence before {sc['first_year']}"
        else:
            exams = pd.concat([pd.read_csv(p, sep="\t", dtype={"mun": str}).assign(year=v)
                               for v in span for p in [f for f in sm.input.screening if f.endswith(f"/{name}_{v}.tsv")]])
            known = exams["mun"].isin(muns)
            ex = exams[known].groupby("mun")["exams"].sum().reindex(muns, fill_value=0)
            py = women[women.index.get_level_values("year").isin(span)].groupby("mun").sum().reindex(muns)
            layer.loc[pd.MultiIndex.from_product([muns, [y]]), name] = (ex / py).to_numpy()
            note = (f"Approved SUS exams {span[0]}-{span[-1]} (processing year) of women aged {a0}-{a1} / women of that "
                    f"age, per year; residence; ignored municipality {exams.loc[~known, 'exams'].sum():,} exams "
                    f"({100 * exams.loc[~known, 'exams'].sum() / exams['exams'].sum():.2f}%)"
                    + ("; includes the COVID-19 fall of 2020-2021" if {2020, 2021} & set(span) else ""))
            print(f"{name} {y}: Brazil {ex.sum() / py.sum():.3f} exams per woman per year", file=sys.stderr)
        labels[name] = e["label"]
        meta.append(dict(variable=name, domain="Health-care supply", label=e["label"], year=y,
                         source="DATASUS SIA/SUS via TabNet (Produção Ambulatorial por local de residência)", note=note))
vc = sm.config["vaccination"]
vac = pd.read_csv(sm.input.vaccination, sep="\t", dtype={"mun": str, "vaccine": str})
vac["vaccine"] = vac["vaccine"].str.zfill(3)
vw = int(vc["window"])
vlabel = "Infant vaccination coverage, mean of 5 vaccines (%)"
for y in years:
    if y in [int(v) for v in vc["years"]]:
        span = list(range(y - vw, y + vw + 1))
        v = vac[vac["year"].isin(span)]
        if set(span) - set(v["year"]) or set(vc["vaccines"]) - set(v["vaccine"]):
            raise ValueError(f"vaccination: years or vaccines missing for {y}")
        t = v.groupby(["mun", "vaccine"])[["doses", "population"]].sum()
        cov = (100 * t["doses"] / t["population"].where(t["population"] > 0)).unstack("vaccine")
        layer.loc[pd.MultiIndex.from_product([muns, [y]]), "vaccination_coverage"] = cov.mean(axis=1).reindex(muns).to_numpy()
        tb = v.groupby("vaccine")[["doses", "population"]].sum()
        print(f"vaccination {y}: Brazil coverage {(100 * tb['doses'] / tb['population']).round(1).to_dict()}",
              file=sys.stderr)
        names = ", ".join(f"{e[2]}" for e in vc["vaccines"].values())
        note = (f"SI-PNI {span[0]}-{span[-1]}; mean of the coverages of {names} (under 1 year; MMR at 1 year); "
                f"place of vaccination, can exceed 100%; BCG left out (given in maternity hospitals)")
        src = "DATASUS SI-PNI vaccination coverage files (CPNIBR)"
    else:
        note, src = "SI-PNI coverage files cover 1994-2019; only 2010 computed", ""
    labels["vaccination_coverage"] = vlabel
    meta.append(dict(variable="vaccination_coverage", domain="Health-care supply", label=vlabel, year=y, source=src,
                     note=note))
layer = layer[list(labels)]
meta = summarise(layer, pd.DataFrame(meta), years)
layer.reset_index().to_csv(sm.output.layer, sep="\t", index=False, float_format="%.4g")
meta.to_csv(sm.output.variables, sep="\t", index=False, float_format="%.4g")
with pd.option_context("display.width", 200, "display.max_columns", 20):
    print(meta.drop(columns=["label", "source", "note", "domain"]).to_string(index=False), file=sys.stderr)
