# Brazil exposome atlas: outcome-agnostic municipal exposome layers, one table per layer keyed on the 6-digit IBGE
# municipality code (root workflow, started 2026-12-05). Scripts live in scripts/<role>/. Outcome inputs and outputs
# live in a sub-folder per outcome group (data/, results/, plots/, logs/<group>/), the exposome at the folder roots.

import os
import re
import urllib.parse
from pathlib import Path

configfile: "config.yaml"

DATA = Path(os.environ["DATA"])
YEARS = [int(y) for y in config["years"]]
POPSVS = DATA / config["population"]["dataset"] / "POPSVS"

SOC = config["socioeconomic"]
SOC_VARS = SOC["variables"]
ATLAS_CODES = sorted({c for v in SOC_VARS.values() for c in v.get("atlas_ratio", [v.get("atlas")]) if c})
CENSUS2022_VARS = [k for k, v in SOC_VARS.items() if "census2022" in v]

PM25 = config["pm25"]
PM25_YEARS = sorted({y + d for y in YEARS for d in range(-PM25["window"], PM25["window"] + 1)})
LAND_COVER_ZIP = DATA / config["land_cover"]["dataset"] / config["land_cover"]["file"]
FIRE = config["fire"]
FIRE_YEARS = sorted({y + d for y in YEARS for d in range(-FIRE["window"], FIRE["window"] + 1)
                     if y + d >= FIRE["first_year"]})
CLIMATE = config["climate"]
CLIMATE_ZIP = DATA / CLIMATE["dataset"] / CLIMATE["file"]
IVS_ZIP = DATA / config["ivs"]["dataset"] / config["ivs"]["file"]
HEALTH = config["health_supply"]
UFS = [l.split("\t")[1] for l in open("data/uf_regions.tsv").read().splitlines()[1:]]
CNES_DIR = DATA / HEALTH["dataset"]
AGRO = config["agro_census"]
AGRO_DIR = DATA / AGRO["dataset"]
SISAGUA = config["sisagua"]
SISAGUA_DIR = DATA / SISAGUA["dataset"]
CLIMATE_YEARS = sorted({y + d for y in YEARS for d in range(-CLIMATE["window"], CLIMATE["window"] + 1)})
NORMAL_YEARS = list(range(CLIMATE["normal"][0], CLIMATE["normal"][1] + 1))
CLIMATE_GRID_YEARS = sorted(set(CLIMATE_YEARS) | set(NORMAL_YEARS))
ELEVATION_ZIP = DATA / config["elevation"]["dataset"] / config["elevation"]["file"]


def census2022_url(name):
    """SIDRA API query of one Census 2022 variable (all municipalities; fixed + varying categories)."""
    c = SOC_VARS[name]["census2022"]
    classification = c["fixed"]
    if "vary" in c:
        cats = ",".join(str(x) for x in dict.fromkeys(c["numerator"] + c["denominator"]))
        classification += f"|{c['vary']}[{cats}]"
    url = SOC["census2022_url"].format(table=c["table"], variable=c["variable"], classification=classification)
    return urllib.parse.quote(url, safe=":/?=&,()'")


# Outcome sources (SIM deaths, SIH admissions): file names and final targets; rules near the end of the file.
OUT_SOURCES = {
    "deaths": dict(
        events="data/deaths_municipality_sex_age_cause.tsv.gz",
        multiple="data/neurodegenerative_diseases/deaths_multiple_cause.tsv.gz",
        state_age="data/neurodegenerative_diseases/deaths_state_sex_age.tsv.gz"),
    "admissions": dict(
        events="data/neurodegenerative_diseases/admissions_municipality_sex_age_cause.tsv.gz",
        multiple="data/neurodegenerative_diseases/admissions_multiple_cause.tsv.gz",
        state_age="data/neurodegenerative_diseases/admissions_state_sex_age.tsv.gz"),
}
OUT_SPECIAL = {"outcome_ill_defined_annual": "admissions_all_cause_annual",
               "outcome_ill_defined_annual_{sex}": "admissions_all_cause_annual_{sex}"}


def opath(path, source):
    """File of a source: death paths as they are; admissions_<basename without outcome_> for the admissions."""
    if source == "deaths":
        return path
    d, base = os.path.split(path)
    stem, ext = base.split(".", 1)
    stem = OUT_SPECIAL.get(stem, "admissions_" + re.sub(r"^outcome_", "", stem))
    return os.path.join(d, f"{stem}.{ext}")


def control_defs(source):
    """Control outcomes of config `outcomes.negative_controls` for one source (prefixes of that source; outcomes
    without prefixes for the source are left out)."""
    out = {}
    for k, o in config["outcomes"]["negative_controls"].items():
        if source in o["prefixes"]:
            out[k] = {**{x: v for x, v in o.items() if x != "prefixes"}, "prefixes": o["prefixes"][source]}
    return out


CONTROL_EVENTS = {"deaths": "data/deaths_municipality_sex_age_cause.tsv.gz",
                  "admissions": "data/neurodegenerative_diseases/admissions_controls_sex_age_cause.tsv.gz"}


def oname(name, source):
    return name if source == "deaths" else f"admissions_{name}"


def outcome_targets(source):
    """Final figures and tables of one source (rule all)."""
    g = "neurodegenerative_diseases"
    files = [f"plots/{g}/{s}.png" for s in config["outcomes"]["smr_maps"]] + [
        f"results/{g}/exwas_outcomes_change.tsv", f"plots/{g}/exwas_outcomes_change.png",
        f"plots/{g}/asr_joinpoint.png", f"plots/{g}/joinpoint_aapc.png",
        f"plots/{g}/apc_effects.png", f"plots/{g}/apc_effects_sex.png", f"plots/{g}/smr_by_fifth.png",
        f"plots/{g}/smr_fifth_ratio_regions.png", f"plots/{g}/asr_sex_ratio.png",
        f"plots/{g}/exwas_sex_comparison.png", f"plots/{g}/exwas_outcomes_change_nonlinear.png",
        f"plots/{g}/exwas_outcomes_change_variance.png"] + [
        f"plots/{g}/exwas_outcomes_change_restricted_{x}.png" for x in config["outcomes"]["exwas"]["restrict_ill_defined"]]
    return [opath(f, source) for f in files]


rule all:
    input:
        "data/municipality_coordinates.tsv",
        "data/municipality_neighbours.tsv",
        "results/layer_socioeconomic.tsv",
        "results/layer_environment.tsv",
        "results/layer_physical.tsv",
        "results/layer_ivs.tsv",
        "results/layer_health_supply.tsv",
        "results/layer_pesticides.tsv",
        "results/layer_ibp.tsv",
        "results/layer_ethnicity.tsv",
        "results/layer_hazards.tsv",
        "results/exposome_long.tsv",
        "results/exposome_dictionary.tsv",
        "plots/altitude_municipality_map.png",
        "results/population_pyramids.tsv",
        expand("plots/population_pyramid_{year}.png", year=config["pyramids"]["years"]),
        expand("plots/{grid}_municipality_map.png", grid=config["maps"]["grids"]),
        "results/maps_data.xlsx",
        expand("plots/maps_correlation_{year}.png", year=YEARS),
        "results/maps_correlation.tsv",
        "results/maps_correlation.xlsx",
        "results/maps_mfa_eigenvalues.tsv",
        "plots/maps_mfa_groups.png",
        "plots/maps_mfa_scores_2d.png",
        [f for s in ("deaths", "admissions") for f in outcome_targets(s)],
        "results/neurodegenerative_diseases/outcome_definitions.tsv",
        "results/sih_admissions_summary.tsv",
        "results/neurodegenerative_diseases/admissions_hospital_outcomes.tsv",
        "results/neurodegenerative_diseases/exwas_source_concordance.tsv",
        "results/neurodegenerative_diseases/exwas_negative_controls.tsv",
        "plots/neurodegenerative_diseases/exwas_mixtures.png",
        "results/sinasc_births_summary.tsv",
        f"plots/{config['births']['group']}/birth_outcome_map.png",
        f"plots/{config['births']['group']}/births_exwas_change.png",
        "data/population_municipality_sex_age.tsv.gz",
        "data/deaths_municipality_sex_age_cause.tsv.gz",
        "results/pesticide_sources_comparison.tsv",


# ---------------------------------------------------------------------------------------------------------------
# Geographic base: mesh, centroids and area, neighbour graph
# ---------------------------------------------------------------------------------------------------------------

rule download_municipality_mesh:
    """IBGE municipality and state boundaries (GeoJSON, current division) into cache/."""
    output:
        municipalities="cache/ibge_municipalities.geojson",
        states="cache/ibge_states.geojson",
    params:
        mesh=config["geo"]["mesh"],
    log:
        "logs/download_municipality_mesh.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/geo/download_ibge_mesh.py"


rule download_municipality_area:
    """IBGE mesh metadata of every municipality (official territorial area, km²) into cache/."""
    output:
        "cache/ibge_municipality_area.json",
    params:
        url=config["geo"]["area_url"],
    log:
        "logs/download_municipality_area.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/development/download_ipeadata.py"


rule download_municipality_names:
    """IBGE localities API: name of every municipality, into cache/."""
    output:
        "cache/ibge_municipality_names.json",
    params:
        url=config["geo"]["names_url"],
    log:
        "logs/download_municipality_names.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/development/download_ipeadata.py"


rule municipality_names:
    """Name, state and region of each municipality of the mesh."""
    input:
        names="cache/ibge_municipality_names.json",
        area="data/municipality_area.tsv",
        uf_regions="data/uf_regions.tsv",
    output:
        "data/municipality_names.tsv",
    log:
        "logs/municipality_names.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/geo/municipality_names.py"


rule municipality_area:
    """Official area of each municipality (km²), compared with the area of the simplified mesh."""
    input:
        metadata="cache/ibge_municipality_area.json",
        coordinates="data/municipality_coordinates.tsv",
    output:
        "data/municipality_area.tsv",
    log:
        "logs/municipality_area.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/geo/municipality_area.py"


rule municipality_centroids:
    """Centroid (lat, lon) and area of each municipality from its IBGE boundary polygon."""
    input:
        municipalities="cache/ibge_municipalities.geojson",
        states="cache/ibge_states.geojson",
        mesh="scripts/geo/mesh.py",
    output:
        "data/municipality_coordinates.tsv",
    params:
        expected=config["geo"]["municipalities"],
    log:
        "logs/municipality_centroids.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/geo/municipality_centroids.py"


rule neighbour_graph:
    """Queen-contiguity graph of the municipalities (islands and separate components linked to the nearest)."""
    input:
        municipalities="cache/ibge_municipalities.geojson",
    output:
        "data/municipality_neighbours.tsv",
    params:
        snap=config["geo"]["snap"],
    log:
        "logs/neighbour_graph.log",
    conda:
        "envs/inla.yaml"
    script:
        "scripts/exposome/neighbour_graph.R"


# ---------------------------------------------------------------------------------------------------------------
# Socioeconomic layer: Atlas DH (2000, 2010), Census 2022 (SIDRA), population density (POPSVS)
# ---------------------------------------------------------------------------------------------------------------

rule download_atlas_series:
    """One Atlas do Desenvolvimento Humano series (Ipeadata API), cached in cache/atlas/."""
    output:
        "cache/atlas/{code}.json",
    params:
        url=lambda w: SOC["atlas_url"].format(code=w.code),
    log:
        "logs/download_atlas_series/{code}.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/development/download_ipeadata.py"


rule download_census2022:
    """One Census 2022 variable for all municipalities (IBGE SIDRA API), cached in cache/census2022/."""
    output:
        "cache/census2022/{name}.json",
    params:
        url=lambda w: census2022_url(w.name),
    log:
        "logs/download_census2022/{name}.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/development/download_ipeadata.py"


rule download_ipca:
    """IPCA index for the months of the income deflator (IBGE SIDRA table 1737)."""
    output:
        "cache/ipca.json",
    params:
        url=urllib.parse.quote(SOC["deflator"]["url"], safe=":/?=&,"),
    log:
        "logs/download_ipca.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/development/download_ipeadata.py"


rule socioeconomic_layer:
    """Socioeconomic, urbanisation, housing and occupation variables per municipality and census year."""
    input:
        atlas=expand("cache/atlas/{code}.json", code=ATLAS_CODES),
        census2022=expand("cache/census2022/{name}.json", name=CENSUS2022_VARS),
        ipca="cache/ipca.json",
        popsvs=[POPSVS / f"POPSBR{y % 100:02d}.zip" for y in YEARS],
        reader="scripts/population/popsvs.py",
        summary="scripts/exposome/layer_summary.py",
        coordinates="data/municipality_coordinates.tsv",
        area="data/municipality_area.tsv",
    output:
        layer="results/layer_socioeconomic.tsv",
        variables="results/layer_socioeconomic_variables.tsv",
    params:
        atlas_dir="cache/atlas",
        census_dir="cache/census2022",
        popdir="scripts/population",
        years=YEARS,
    log:
        "logs/socioeconomic_layer.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/socioeconomic_layer.py"


# ---------------------------------------------------------------------------------------------------------------
# Environment layer: PM2.5 (satellite), land use (MapBiomas), climate (BR-DWGD)
# ---------------------------------------------------------------------------------------------------------------

rule download_pm25:
    """One annual satellite PM2.5 grid (ACAG SatPM V6.GL.03, 0.01 degree, South America; heavy: stored under $DATA)."""
    output:
        str(DATA / PM25["dataset"] / PM25["file"].replace("{year}", "{year,[0-9]+}", 1)),
    log:
        "logs/download_pm25/{year}.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/download_pm25.py"


rule pm25_by_municipality:
    """Mean annual PM2.5 of the grid cells inside each municipality, for every year of the census-year windows."""
    input:
        grids=[DATA / PM25["dataset"] / PM25["file"].format(year=y) for y in PM25_YEARS],
        municipalities="cache/ibge_municipalities.geojson",
        states="cache/ibge_states.geojson",
        coordinates="data/municipality_coordinates.tsv",
        mesh="scripts/geo/mesh.py",
    output:
        "data/municipality_pm25.tsv",
    params:
        years=PM25_YEARS,
        geo="scripts/geo",
    log:
        "logs/pm25_by_municipality.log",
    conda:
        "envs/spatial.yaml"
    script:
        "scripts/exposome/pm25_by_municipality.py"


rule download_mapbiomas:
    """MapBiomas Collection 11 land cover statistics per municipality (zip with one .xlsx; stored under $DATA)."""
    output:
        LAND_COVER_ZIP,
    params:
        url=config["land_cover"]["url"],
        expect=".xlsx",
    log:
        "logs/download_mapbiomas.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/development/download_gdrive.py"


rule land_cover_by_municipality:
    """Share of each municipality's mapped area in the configured land cover groups, per census year."""
    input:
        LAND_COVER_ZIP,
    output:
        "data/municipality_land_cover.tsv",
    log:
        "logs/land_cover_by_municipality.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/land_cover_by_municipality.py"


rule download_climate:
    """BR-DWGD monthly grids (0.1 degree, 1961-2025; zip of NetCDF files from the authors' Google Drive) into $DATA."""
    output:
        CLIMATE_ZIP,
    params:
        url=CLIMATE["url"],
        expect=".nc",
    log:
        "logs/download_climate.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/development/download_gdrive.py"


rule download_climate_daily:
    """BR-DWGD daily grids of pr, Tmax and Tmin (zip of NetCDF files, 7.2 GB) into $DATA."""
    output:
        str(DATA / CLIMATE["dataset"] / CLIMATE["daily_file"]),
    params:
        url=CLIMATE["daily_url"],
        expect=".nc",
    log:
        "logs/download_climate_daily.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/development/download_gdrive.py"


rule climate_by_municipality:
    """Annual climate per municipality (area-weighted mean of the BR-DWGD cells): census-year windows and normal."""
    input:
        grids=CLIMATE_ZIP,
        municipalities="cache/ibge_municipalities.geojson",
        states="cache/ibge_states.geojson",
        coordinates="data/municipality_coordinates.tsv",
        mesh="scripts/geo/mesh.py",
        zonal="scripts/climate/zonal.py",
    output:
        "data/municipality_climate.tsv",
    params:
        years=CLIMATE_GRID_YEARS,
        geo="scripts/geo",
    log:
        "logs/climate_by_municipality.log",
    conda:
        "envs/spatial.yaml"
    script:
        "scripts/climate/climate_grid_by_municipality.py"


rule download_fire:
    """One year of INPE reference-satellite fire hotspots (CSV in a zip), kept in $DATA."""
    output:
        str(DATA / FIRE["dataset"] / FIRE["file"].replace("{year}", "{year,[0-9]+}", 1)),
    params:
        url=lambda w: FIRE["url"].format(year=w.year),
    log:
        "logs/download_fire/{year}.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/development/download_http.py"


rule fire_by_municipality:
    """Fire hotspots per municipality and year (point-in-polygon on the IBGE mesh)."""
    input:
        zips=[str(DATA / FIRE["dataset"] / FIRE["file"].format(year=y)) for y in FIRE_YEARS],
        municipalities="cache/ibge_municipalities.geojson",
        states="cache/ibge_states.geojson",
        uf_regions="data/uf_regions.tsv",
        mesh="scripts/geo/mesh.py",
    output:
        "data/municipality_fire.tsv",
    params:
        years=FIRE_YEARS,
        geo="scripts/geo",
    log:
        "logs/fire_by_municipality.log",
    conda:
        "envs/spatial.yaml"
    script:
        "scripts/geo/fire_by_municipality.py"


NO2 = config["no2"]
NO2_YEARS = sorted({y for ys in NO2["census_years"].values() for y in ys})


rule no2_by_municipality:
    """Annual surface NO2 per municipality (mean of the 1 km cells whose centre is inside the polygon)."""
    input:
        grids=[str(DATA / NO2["dataset"] / NO2["file"].format(year=y)) for y in NO2_YEARS],
        municipalities="cache/ibge_municipalities.geojson",
        states="cache/ibge_states.geojson",
        coordinates="data/municipality_coordinates.tsv",
        mesh="scripts/geo/mesh.py",
    output:
        "data/municipality_no2.tsv",
    params:
        geo="scripts/geo",
        years=NO2_YEARS,
    log:
        "logs/no2_by_municipality.log",
    conda:
        "envs/raster.yaml"
    script:
        "scripts/geo/no2_by_municipality.py"


rule environment_layer:
    """PM2.5, NO2, fire hotspots and land use per municipality and census year; climate is in the physical layer."""
    input:
        pm25="data/municipality_pm25.tsv",
        fire="data/municipality_fire.tsv",
        no2="data/municipality_no2.tsv",
        land_cover="data/municipality_land_cover.tsv",
        coordinates="data/municipality_coordinates.tsv",
        area="data/municipality_area.tsv",
        summary="scripts/exposome/layer_summary.py",
    output:
        layer="results/layer_environment.tsv",
        variables="results/layer_environment_variables.tsv",
    params:
        years=YEARS,
    log:
        "logs/environment_layer.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/environment_layer.py"


# ---------------------------------------------------------------------------------------------------------------
# Social vulnerability layer: IVS (IPEA), census years 2000 and 2010; database downloaded by hand into $DATA
# ---------------------------------------------------------------------------------------------------------------

rule ivs_layer:
    """IVS and its three dimensions per municipality (IPEA database, total of colour, sex and urban/rural)."""
    input:
        ivs=IVS_ZIP,
        coordinates="data/municipality_coordinates.tsv",
        socioeconomic="results/layer_socioeconomic.tsv",
        summary="scripts/exposome/layer_summary.py",
    output:
        layer="results/layer_ivs.tsv",
        variables="results/layer_ivs_variables.tsv",
    params:
        years=YEARS,
    log:
        "logs/ivs_layer.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/ivs_layer.py"


# ---------------------------------------------------------------------------------------------------------------
# Health-care supply layer: DATASUS CNES (beds, professionals, ESF teams, equipment, oncology centres), July
# ---------------------------------------------------------------------------------------------------------------

def cnes_yymm(year):
    return f"{int(year) % 100:02d}{int(HEALTH['month']):02d}"


rule download_cnes:
    """One CNES file type for one census year: the 27 state files of the competence month (FTP, size checked)."""
    output:
        expand(str(CNES_DIR / "{{type}}" / "{{type}}{uf}{{yymm}}.dbc"), uf=UFS),
    params:
        urls=lambda w: [HEALTH["url"].format(type=w.type, uf=uf, yymm=w.yymm) for uf in UFS],
    log:
        "logs/download_cnes_{type}_{yymm}.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/development/download_datasus_ftp.py"


rule cnes_by_municipality:
    """CNES counts per municipality where the establishment is located (aggregates only; PF never leaves $DATA)."""
    input:
        files=[str(CNES_DIR / t / f"{t}{uf}{cnes_yymm(y)}.dbc")
               for y in HEALTH["years"] for t in HEALTH["types"] for uf in UFS],
    output:
        "data/municipality_health_supply_counts.tsv",
    params:
        years=HEALTH["years"],
        ufs=UFS,
        cnes_dir=str(CNES_DIR),
    log:
        "logs/cnes_by_municipality.log",
    conda:
        "envs/dbc.yaml"
    script:
        "scripts/health/cnes_by_municipality.py"


SCREEN = config["screening"]
SCREEN_YEARS = sorted({y + d for y in YEARS for d in range(-SCREEN["window"], SCREEN["window"] + 1)
                       if y + d >= SCREEN["first_year"]})
SCREEN_DIR = DATA / SCREEN["dataset"]


rule download_screening:
    """SUS screening exams of one year by municipality of residence (DATASUS TabNet SIA query), kept in $DATA."""
    output:
        str(SCREEN_DIR / "{exam}_{year}.tsv"),
    params:
        exam=lambda w: SCREEN["exams"][w.exam],
    log:
        "logs/download_screening/{exam}_{year}.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/health/download_tabnet_sia.py"


VACC = config["vaccination"]
VACC_YEARS = [y + d for y in VACC["years"] for d in range(-VACC["window"], VACC["window"] + 1)]
VACC_FILES = [str(DATA / VACC["dataset"] / VACC["file"].format(yy=f"{y % 100:02d}")) for y in VACC_YEARS]


rule download_pni:
    """SI-PNI national coverage files of the vaccination window (FTP, size checked), kept in $DATA."""
    output:
        VACC_FILES,
    params:
        urls=[VACC["url"].format(yy=f"{y % 100:02d}") for y in VACC_YEARS],
    log:
        "logs/download_pni.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/development/download_datasus_ftp.py"


rule vaccination_by_municipality:
    """Doses applied and target population per municipality, year and vaccine (SI-PNI coverage files)."""
    input:
        files=VACC_FILES,
        coordinates="data/municipality_coordinates.tsv",
    output:
        "data/municipality_vaccination.tsv",
    log:
        "logs/vaccination_by_municipality.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/health/vaccination_by_municipality.py"


SISVAN = config["sisvan"]


rule download_sisvan:
    """SISVAN nutritional-status records of one year (OpenDataSUS S3 zip), kept in $DATA."""
    output:
        str(DATA / SISVAN["dataset"] / "sisvan_estado_nutricional_{year}.zip"),
    params:
        url=lambda w: SISVAN["url"].format(year=w.year),
    log:
        "logs/download_sisvan/{year}.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/development/download_http.py"


rule sisvan_by_municipality:
    """Adults assessed and adults with obesity per municipality (SISVAN records of the census years; aggregates only)."""
    input:
        files=[str(DATA / SISVAN["dataset"] / f"sisvan_estado_nutricional_{y}.zip") for y in SISVAN["years"]],
        coordinates="data/municipality_coordinates.tsv",
    output:
        "data/municipality_sisvan.tsv",
    params:
        years=SISVAN["years"],
    log:
        "logs/sisvan_by_municipality.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/nutrition/sisvan_by_municipality.py"


rule nutrition_layer:
    """Adult obesity prevalence and SISVAN coverage per municipality and census year."""
    input:
        sisvan="data/municipality_sisvan.tsv",
        population="data/population_municipality_sex_age.tsv.gz",
        coordinates="data/municipality_coordinates.tsv",
        summary="scripts/exposome/layer_summary.py",
    output:
        layer="results/layer_nutrition.tsv",
        variables="results/layer_nutrition_variables.tsv",
    params:
        years=YEARS,
    log:
        "logs/nutrition_layer.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/nutrition_layer.py"


rule health_supply_layer:
    """Rates per population (POPSVS of the census year), ESF coverage and distance to the nearest service."""
    input:
        counts="data/municipality_health_supply_counts.tsv",
        coordinates="data/municipality_coordinates.tsv",
        popsvs=[POPSVS / f"POPSBR{y % 100:02d}.zip" for y in HEALTH["years"]],
        reader="scripts/population/popsvs.py",
        summary="scripts/exposome/layer_summary.py",
        screening=[str(SCREEN_DIR / f"{e}_{y}.tsv") for e in SCREEN["exams"] for y in SCREEN_YEARS],
        vaccination="data/municipality_vaccination.tsv",
        population="data/population_municipality_sex_age.tsv.gz",
    output:
        layer="results/layer_health_supply.tsv",
        variables="results/layer_health_supply_variables.tsv",
    params:
        years=YEARS,
        popdir="scripts/population",
    log:
        "logs/health_supply_layer.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/health_supply_layer.py"


# ---------------------------------------------------------------------------------------------------------------
# Pesticides: Censo Agropecuário 2006 / 2017 (layer) and SISAGUA drinking-water analyses (comparison, not a layer yet)
# ---------------------------------------------------------------------------------------------------------------

rule download_agro_census:
    """Farm establishments, total and that used pesticides, per municipality (IBGE SIDRA), kept in $DATA."""
    output:
        str(AGRO_DIR / "pesticides_{census}.json"),
    params:
        url=lambda w: AGRO["url"].format(period=w.census, **AGRO["censuses"][w.census]),
    log:
        "logs/download_agro_census_{census}.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/development/download_ipeadata.py"


POISON = config["pesticide_poisoning"]
POISON_YEARS = sorted({y + d for y in YEARS for d in range(-POISON["window"], POISON["window"] + 1)
                       if y + d >= POISON["first_year"]})
POISON_DIR = DATA / POISON["dataset"]


rule download_sinan_iexo:
    """SINAN exogenous intoxication national files of the census-year windows (FTP, size checked), kept in $DATA."""
    output:
        [str(POISON_DIR / POISON["file"].format(yy=f"{y % 100:02d}")) for y in POISON_YEARS],
    params:
        urls=[POISON["url" if y <= POISON["final_last_year"] else "url_prelim"].format(yy=f"{y % 100:02d}")
              for y in POISON_YEARS],
    log:
        "logs/download_sinan_iexo.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/development/download_datasus_ftp.py"


rule pesticide_poisoning_by_municipality:
    """Confirmed pesticide poisonings per municipality of residence and year (SINAN IEXO; aggregates only)."""
    input:
        files=[str(POISON_DIR / POISON["file"].format(yy=f"{y % 100:02d}")) for y in POISON_YEARS],
        reader="scripts/development/dbc_reader.py",
        coordinates="data/municipality_coordinates.tsv",
    output:
        "data/municipality_pesticide_poisoning.tsv",
    params:
        years=POISON_YEARS,
    log:
        "logs/pesticide_poisoning_by_municipality.log",
    conda:
        "envs/dbc.yaml"
    script:
        "scripts/health/pesticide_poisoning_by_municipality.py"


rule pesticide_layer:
    """Pesticide use (Censo Agro 2006 -> 2010, 2017 -> 2022) and confirmed pesticide poisonings (SINAN)."""
    input:
        census=expand(str(AGRO_DIR / "pesticides_{census}.json"), census=list(AGRO["censuses"])),
        poisoning="data/municipality_pesticide_poisoning.tsv",
        population="data/population_municipality_sex_age.tsv.gz",
        coordinates="data/municipality_coordinates.tsv",
        area="data/municipality_area.tsv",
        summary="scripts/exposome/layer_summary.py",
    output:
        layer="results/layer_pesticides.tsv",
        variables="results/layer_pesticides_variables.tsv",
    params:
        years=YEARS,
        censuses=list(AGRO["censuses"]),
    log:
        "logs/pesticide_layer.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/pesticide_layer.py"


rule download_sisagua:
    """One year of SISAGUA semestral control analyses (zip with one CSV), size checked."""
    output:
        str(SISAGUA_DIR / "controle_semestral_{year}_csv.zip"),
    params:
        url=lambda w: SISAGUA["url"].format(year=w.year),
    log:
        "logs/download_sisagua_{year}.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/development/download_http.py"


rule sisagua_by_municipality:
    """Pesticide and nitrate analyses of treated water per municipality and year (all results kept, by kind)."""
    input:
        expand(str(SISAGUA_DIR / "controle_semestral_{year}_csv.zip"), year=SISAGUA["years"]),
    output:
        "data/municipality_sisagua.tsv",
    params:
        years=SISAGUA["years"],
    log:
        "logs/sisagua_by_municipality.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/water/sisagua_by_municipality.py"


rule compare_pesticide_sources:
    """Censo Agro 2017 pesticide use vs SISAGUA 2020-2024 indicators (raw and with the suspect results set apart)."""
    input:
        sisagua="data/municipality_sisagua.tsv",
        pesticides="results/layer_pesticides.tsv",
        uf_regions="data/uf_regions.tsv",
    output:
        "results/pesticide_sources_comparison.tsv",
    log:
        "logs/compare_pesticide_sources.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/water/compare_pesticide_sources.py"


# ---------------------------------------------------------------------------------------------------------------
# Deprivation: Brazilian Deprivation Index (IBP, CIDACS), Census 2010; file downloaded by hand into $DATA
# ---------------------------------------------------------------------------------------------------------------

rule ibp_layer:
    """IBP score per municipality (2010 only), with direction checks against the socioeconomic and IVS layers."""
    input:
        ibp=DATA / config["ibp"]["dataset"] / config["ibp"]["file"],
        coordinates="data/municipality_coordinates.tsv",
        socioeconomic="results/layer_socioeconomic.tsv",
        ivs="results/layer_ivs.tsv",
        summary="scripts/exposome/layer_summary.py",
    output:
        layer="results/layer_ibp.tsv",
        variables="results/layer_ibp_variables.tsv",
    params:
        years=YEARS,
    log:
        "logs/ibp_layer.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/ibp_layer.py"


# ---------------------------------------------------------------------------------------------------------------
# Physical layer: latitude, longitude, altitude (WorldClim 30") and climate (BR-DWGD census-year windows + normal)
# ---------------------------------------------------------------------------------------------------------------

rule download_elevation:
    """WorldClim 2.1 elevation, 30 arc-seconds (global GeoTIFF in a zip), size checked."""
    output:
        ELEVATION_ZIP,
    params:
        url=config["elevation"]["url"],
    log:
        "logs/download_elevation.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/development/download_http.py"


rule elevation_by_municipality:
    """Mean and SD of the elevation cells whose centre is inside each municipality polygon."""
    input:
        grid=ELEVATION_ZIP,
        municipalities="cache/ibge_municipalities.geojson",
        states="cache/ibge_states.geojson",
        coordinates="data/municipality_coordinates.tsv",
        mesh="scripts/geo/mesh.py",
    output:
        "data/municipality_elevation.tsv",
    params:
        geo="scripts/geo",
    log:
        "logs/elevation_by_municipality.log",
    conda:
        "envs/raster.yaml"
    script:
        "scripts/geo/elevation_by_municipality.py"


rule physical_layer:
    """Latitude, longitude, altitude, climate of each census year (window mean) and climate normal."""
    input:
        coordinates="data/municipality_coordinates.tsv",
        elevation="data/municipality_elevation.tsv",
        climate="data/municipality_climate.tsv",
        summary="scripts/exposome/layer_summary.py",
    output:
        layer="results/layer_physical.tsv",
        variables="results/layer_physical_variables.tsv",
    params:
        years=YEARS,
        normal=NORMAL_YEARS,
    log:
        "logs/physical_layer.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/physical_layer.py"


# ---------------------------------------------------------------------------------------------------------------
# Ethnicity: colour or race of the resident population (IBGE censuses 2000, 2010, 2022; SIDRA)
# ---------------------------------------------------------------------------------------------------------------

RACE = config["ethnicity"]
RACE_DIR = DATA / RACE["dataset"]


rule download_race:
    """Resident population by colour or race per municipality (one SIDRA table and its periods), kept in $DATA."""
    output:
        str(RACE_DIR / "{query}.json"),
    params:
        url=lambda w: RACE["url"].format(**RACE["queries"][w.query]),
    log:
        "logs/download_race_{query}.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/development/download_ipeadata.py"


rule ethnicity_layer:
    """Share of the resident population in each IBGE colour or race category, census years 2000, 2010, 2022."""
    input:
        queries=expand(str(RACE_DIR / "{query}.json"), query=list(RACE["queries"])),
        coordinates="data/municipality_coordinates.tsv",
        summary="scripts/exposome/layer_summary.py",
    output:
        layer="results/layer_ethnicity.tsv",
        variables="results/layer_ethnicity_variables.tsv",
    params:
        years=YEARS,
        queries=list(RACE["queries"]),
    log:
        "logs/ethnicity_layer.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/ethnicity_layer.py"


# ---------------------------------------------------------------------------------------------------------------
# Analysis copies of population and deaths (user decision 2026-12-05: analyses read data/ on the SSD, never $DATA)
# ---------------------------------------------------------------------------------------------------------------

POP_YEARS = list(range(config["population"]["years"][0], config["population"]["years"][1] + 1))
SIM = config["sim"]
SIM_YEARS = list(range(SIM["years"][0], SIM["years"][1] + 1))


rule population_by_municipality:
    """POPSVS population by municipality x year x sex x 5-year age group, every year."""
    input:
        popsvs=[POPSVS / f"POPSBR{y % 100:02d}.zip" for y in POP_YEARS],
        reader="scripts/population/popsvs.py",
        coordinates="data/municipality_coordinates.tsv",
    output:
        "data/population_municipality_sex_age.tsv.gz",
    params:
        years=POP_YEARS,
        popdir=str(Path(workflow.basedir) / "scripts" / "population"),
    log:
        "logs/population_by_municipality.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/population/population_by_municipality.py"


rule sim_deaths_year:
    """Deaths of one SIM year by municipality of residence x sex x 5-year age group x 3-character ICD-10 cause."""
    input:
        dbc=str(DATA / SIM["dataset"] / SIM["file"].replace("{year}", "{year}")),
    output:
        temp("data/sim_deaths/{year}.tsv.gz"),
    log:
        "logs/sim_deaths/{year}.log",
    conda:
        "envs/dbc.yaml"
    script:
        "scripts/mortality/sim_deaths_by_municipality.py"


rule sim_deaths:
    """All SIM years in one table; codes outside the IBGE mesh are reported (kept, not dropped)."""
    input:
        years=expand("data/sim_deaths/{year}.tsv.gz", year=SIM_YEARS),
        coordinates="data/municipality_coordinates.tsv",
    output:
        "data/deaths_municipality_sex_age_cause.tsv.gz",
    log:
        "logs/sim_deaths.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/mortality/merge_sim_deaths.py"


# ---------------------------------------------------------------------------------------------------------------
# SINASC live births and SIH/SUS hospital admissions (outcome sources; user request 2026-12-06)
# ---------------------------------------------------------------------------------------------------------------

SINASC = config["sinasc"]
SINASC_YEARS = list(range(SINASC["years"][0], SINASC["years"][1] + 1))
SINASC_DIR = DATA / SINASC["dataset"]
SIH = config["sih"]
SIH_YEARS = list(range(SIH["years"][0], SIH["years"][1] + 1))
SIH_DIR = DATA / SIH["dataset"]


def sih_files(year):
    """The 27 x 12 RD files of one year in $DATA."""
    return [str(SIH_DIR / SIH["file"].format(uf=uf, yy=f"{int(year) % 100:02d}", mm=f"{m:02d}"))
            for uf in UFS for m in range(1, 13)]


rule download_sinasc:
    """SINASC live-birth files of one year, all states (FTP, case-insensitive names, size checked), kept in $DATA."""
    output:
        [str(SINASC_DIR / SINASC["file"].format(uf=uf, year="{year}")) for uf in UFS],
    params:
        directory=SINASC["ftp_dir"],
        names=lambda w: [SINASC["file"].format(uf=uf, year=w.year) for uf in UFS],
    log:
        "logs/download_sinasc/{year}.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/development/download_datasus_ftp_dir.py"


rule download_sih:
    """SIH/SUS RD files of one year (27 states x 12 competence months; FTP, size checked), kept in $DATA."""
    output:
        [str(SIH_DIR / SIH["file"].format(uf=uf, yy="{yy}", mm=f"{m:02d}")) for uf in UFS for m in range(1, 13)],
    params:
        directory=SIH["ftp_dir"],
        names=lambda w: [SIH["file"].format(uf=uf, yy=w.yy, mm=f"{m:02d}") for uf in UFS for m in range(1, 13)],
    log:
        "logs/download_sih/{yy}.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/development/download_datasus_ftp_dir.py"


SIA_AM = config["sia_am"]
SIA_AM_YEARS = list(range(SIA_AM["years"][0], SIA_AM["years"][1] + 1))
SIA_AM_DIR = DATA / SIA_AM["dataset"]


rule download_sia_am:
    """SIA APAC-medication (CEAF) files of one year, every state-month on the FTP; manifest lists missing ones."""
    output:
        str(SIA_AM_DIR / "manifest_{year}.tsv"),
    params:
        directory=SIA_AM["ftp_dir"],
        pattern=lambda w: rf"{SIA_AM['prefix']}[A-Z]{{2}}{int(w.year) % 100:02d}\d{{2}}\.dbc",
        expected=lambda w: [f"{SIA_AM['prefix']}{uf}{int(w.year) % 100:02d}{m:02d}.DBC" for uf in UFS
                            for m in range(1, 13)],
        dest=str(SIA_AM_DIR),
    log:
        "logs/download_sia_am/{year}.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/development/download_datasus_ftp_listing.py"


rule ceaf_dispensing_year:
    """CEAF drug authorisations of one processing year by competence x municipality x sex x age x ICD-10 x drug."""
    input:
        manifest=str(SIA_AM_DIR / "manifest_{year}.tsv"),
        reader="scripts/development/dbc_reader.py",
    output:
        temp("data/ceaf_dispensing/{year}.tsv.gz"),
    log:
        "logs/ceaf_dispensing/{year}.log",
    conda:
        "envs/dbc.yaml"
    script:
        "scripts/pharmacy/ceaf_by_municipality.py"


rule ceaf_dispensing:
    """All CEAF years summed by competence year; national summary per outcome."""
    input:
        years=expand("data/ceaf_dispensing/{year}.tsv.gz", year=SIA_AM_YEARS),
    output:
        table="data/neurodegenerative_diseases/ceaf_dispensing.tsv.gz",
        summary="results/neurodegenerative_diseases/ceaf_summary.tsv",
    params:
        years=SIA_AM["years"],
    log:
        "logs/neurodegenerative_diseases/ceaf_dispensing.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/pharmacy/ceaf_merge.py"


rule sinasc_births_year:
    """Live births of one year by municipality of residence x mother's age group (weight, gestation, Apgar, anomaly
    counts) and births per 3-character Q code of the congenital anomalies."""
    input:
        files=[str(SINASC_DIR / SINASC["file"].format(uf=uf, year="{year}")) for uf in UFS],
        reader="scripts/development/dbc_reader.py",
    output:
        births=temp("data/sinasc_births/{year}.tsv.gz"),
        anomalies=temp("data/sinasc_anomalies/{year}.tsv.gz"),
    params:
        dbc_dir=str(Path(workflow.basedir) / "scripts" / "development"),
    log:
        "logs/sinasc_births/{year}.log",
    conda:
        "envs/dbc.yaml"
    script:
        "scripts/births/sinasc_births_year.py"


rule sinasc_births:
    """All SINASC years in two tables (births by mother's age group; births per anomaly code) + a yearly summary."""
    input:
        births=expand("data/sinasc_births/{year}.tsv.gz", year=SINASC_YEARS),
        anomalies=expand("data/sinasc_anomalies/{year}.tsv.gz", year=SINASC_YEARS),
        coordinates="data/municipality_coordinates.tsv",
    output:
        births="data/births_municipality_mother_age.tsv.gz",
        anomalies="data/birth_anomalies_municipality.tsv.gz",
        summary="results/sinasc_births_summary.tsv",
    log:
        "logs/sinasc_births.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/births/merge_sinasc_births.py"


rule sih_admissions_year:
    """SUS admissions (AIH type 1) of one competence year by municipality of residence x sex x age group x main
    diagnosis (3 characters): admissions, in-hospital deaths, days, ICU admissions, cost."""
    input:
        files=lambda w: sih_files(w.year),
        reader="scripts/development/dbc_reader.py",
    output:
        "data/sih_admissions/{year}.tsv.gz",
    params:
        dbc_dir=str(Path(workflow.basedir) / "scripts" / "development"),
    log:
        "logs/sih_admissions/{year}.log",
    conda:
        "envs/dbc.yaml"
    script:
        "scripts/hospital/sih_admissions_year.py"


rule sih_outcomes_year:
    """SUS admissions of one year for the outcome series: any mention (main + secondary diagnoses) by municipality, and
    every series by state x sex x age group up to 90+ (age-period-cohort models)."""
    input:
        files=lambda w: sih_files(w.year),
    output:
        multiple=temp("data/neurodegenerative_diseases/sih_multiple_cause/{year}.tsv.gz"),
        state_age=temp("data/neurodegenerative_diseases/sih_state_age/{year}.tsv.gz"),
    log:
        "logs/neurodegenerative_diseases/sih_outcomes/{year}.log",
    conda:
        "envs/dbc.yaml"
    script:
        "scripts/hospital/sih_outcomes_year.py"


rule sih_outcomes:
    """All years of the SIH outcome series: any-mention admissions by municipality, all series by state to 90+."""
    input:
        multiple=expand("data/neurodegenerative_diseases/sih_multiple_cause/{year}.tsv.gz", year=SIH_YEARS),
        state_age=expand("data/neurodegenerative_diseases/sih_state_age/{year}.tsv.gz", year=SIH_YEARS),
    output:
        multiple="data/neurodegenerative_diseases/admissions_multiple_cause.tsv.gz",
        state_age="data/neurodegenerative_diseases/admissions_state_sex_age.tsv.gz",
    log:
        "logs/neurodegenerative_diseases/sih_outcomes.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/hospital/merge_sih_outcomes.py"


rule sih_admissions_cause:
    """Compact admission table for the outcome analyses: year x municipality x sex x age group x main diagnosis, with
    the diagnoses that are neither outcome codes nor reference prefixes summed into cause "*"."""
    input:
        expand("data/sih_admissions/{year}.tsv.gz", year=SIH_YEARS),
    output:
        "data/neurodegenerative_diseases/admissions_municipality_sex_age_cause.tsv.gz",
    log:
        "logs/neurodegenerative_diseases/sih_admissions_cause.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/hospital/sih_admissions_cause.py"


rule sih_admissions:
    """Yearly summary of the SIH tables (admissions, deaths, unknown fields, codes outside the mesh, by ICD chapter)."""
    input:
        years=expand("data/sih_admissions/{year}.tsv.gz", year=SIH_YEARS),
        coordinates="data/municipality_coordinates.tsv",
    output:
        "results/sih_admissions_summary.tsv",
    log:
        "logs/sih_admissions.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/hospital/sih_admissions_summary.py"


BIRTHS = config["births"]


rule birth_outcomes:
    """Maternal-age-standardised O/E of the live-birth indicators per municipality and period; yearly %."""
    input:
        births="data/births_municipality_mother_age.tsv.gz",
        anomalies="data/birth_anomalies_municipality.tsv.gz",
        coordinates="data/municipality_coordinates.tsv",
        regions="data/uf_regions.tsv",
    output:
        observed_expected=f"data/{BIRTHS['group']}/birth_observed_expected.tsv",
        annual=f"data/{BIRTHS['group']}/birth_observed_expected_annual.tsv.gz",
        registry=f"data/{BIRTHS['group']}/birth_unknown_annual.tsv.gz",
        summary=f"results/{BIRTHS['group']}/birth_outcome_summary.tsv",
        by_year=f"results/{BIRTHS['group']}/birth_indicators_by_year.tsv",
        national=f"results/{BIRTHS['group']}/birth_national_proportions.tsv",
    log:
        f"logs/{BIRTHS['group']}/birth_outcomes.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/births/birth_outcomes.py"


rule plot_birth_outcomes:
    """Quintile maps of the birth O/E (two figures) and the yearly indicator trends."""
    input:
        observed_expected=f"data/{BIRTHS['group']}/birth_observed_expected.tsv",
        summary=f"results/{BIRTHS['group']}/birth_outcome_summary.tsv",
        by_year=f"results/{BIRTHS['group']}/birth_indicators_by_year.tsv",
        regions="data/uf_regions.tsv",
        municipalities="cache/ibge_municipalities.geojson",
        states="cache/ibge_states.geojson",
        mesh="scripts/geo/mesh.py",
        outline="scripts/geo/outline.py",
        classes="scripts/exposome/grid_classes.py",
        maps="scripts/outcomes/ratio_maps.py",
        style="scripts/mortality/plot_style.py",
    output:
        map_main=f"plots/{BIRTHS['group']}/birth_outcome_map.png",
        map_more=f"plots/{BIRTHS['group']}/birth_outcome_map_more.png",
        trend=f"plots/{BIRTHS['group']}/birth_indicators_trend.png",
        quintiles=f"results/{BIRTHS['group']}/birth_outcome_quintiles.tsv",
    log:
        f"logs/{BIRTHS['group']}/plot_birth_outcomes.log",
    conda:
        "envs/report.yaml"
    script:
        "scripts/births/plot_birth_outcomes.py"


rule admissions_hospital_outcomes:
    """Admission-only extra: in-hospital mortality, length of stay, ICU use and cost per outcome x period / year."""
    input:
        admissions=expand("data/sih_admissions/{year}.tsv.gz", year=SIH_YEARS),
        regions="data/uf_regions.tsv",
    output:
        "results/neurodegenerative_diseases/admissions_hospital_outcomes.tsv",
    log:
        "logs/neurodegenerative_diseases/admissions_hospital_outcomes.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/hospital/admissions_hospital_outcomes.py"


EXWAS_SETS = {
    "births": dict(
        group=BIRTHS["group"], prefix="birth", oe="birth_observed_expected.tsv",
        registry="birth_unknown_annual.tsv.gz",
        settings=dict(definitions=list(BIRTHS["indicators"]), periods=BIRTHS["change"]["periods"])),
}
EXWAS_TEXT = {
    "births": dict(labels={k: v["label"] for k, v in BIRTHS["indicators"].items()}, noun="live-birth outcomes",
                   ratio="O/E", cases="births with the outcome", standard="proportions by mother's 5-year age",
                   adjuster="% of births with an unknown value", note="Only years after the 2011 birth-certificate "
                   "change. Anomaly registration improved a lot: changes partly reflect better recording."),
}


rule exwas_other_change:
    """Change ExWAS of the SINASC birth outcomes (same model as the deaths)."""
    wildcard_constraints:
        kind="births",
        group="births",
    input:
        observed_expected=lambda w: f"data/{EXWAS_SETS[w.kind]['group']}/{EXWAS_SETS[w.kind]['oe']}",
        registry=lambda w: f"data/{EXWAS_SETS[w.kind]['group']}/{EXWAS_SETS[w.kind]['registry']}",
        exposome="results/exposome_census_mean.tsv",
        coordinates="data/municipality_coordinates.tsv",
        variables="scripts/exposome/map_variables.py",
    output:
        "results/{group}/{kind}_exwas_change.tsv",
    params:
        settings=lambda w: EXWAS_SETS[w.kind]["settings"],
    log:
        "logs/{group}/{kind}_exwas_change.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/outcomes/exwas_outcomes_change.py"


rule plot_exwas_other_change:
    """Heatmap of the change ExWAS of the SINASC birth outcomes."""
    wildcard_constraints:
        kind="births",
        group="births",
    input:
        table="results/{group}/{kind}_exwas_change.tsv",
        variables="scripts/exposome/map_variables.py",
        style="scripts/mortality/plot_style.py",
    output:
        change="plots/{group}/{kind}_exwas_change.png",
    params:
        settings=lambda w: EXWAS_SETS[w.kind]["settings"] | EXWAS_TEXT[w.kind],
    log:
        "logs/{group}/plot_{kind}_exwas_change.log",
    conda:
        "envs/report.yaml"
    script:
        "scripts/outcomes/plot_outcomes_change.py"


# ---------------------------------------------------------------------------------------------------------------
# Stage E: long exposome table and variable dictionary
# ---------------------------------------------------------------------------------------------------------------

EXPOSOME_LAYERS = config["exposome"]["layers"]


rule exposome_long:
    """All layers in one long table (mun, year, variable, value) + the variable dictionary."""
    input:
        layers=expand("results/layer_{layer}.tsv", layer=EXPOSOME_LAYERS),
        variables=expand("results/layer_{layer}_variables.tsv", layer=EXPOSOME_LAYERS),
        coordinates="data/municipality_coordinates.tsv",
    output:
        long="results/exposome_long.tsv",
        dictionary="results/exposome_dictionary.tsv",
        years="results/exposome_dictionary_years.tsv",
    params:
        layers=EXPOSOME_LAYERS,
        years=YEARS,
    log:
        "logs/exposome_long.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/exposome_long.py"


rule exposome_census_mean:
    """Exposome averaged over census years (config outcomes.exwas.exposome_means) for the outcome ExWAS."""
    input:
        exposome="results/exposome_long.tsv",
    output:
        mean="results/exposome_census_mean.tsv",
        variables="results/exposome_census_mean_variables.tsv",
    log:
        "logs/exposome_census_mean.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/census_mean.py"


# ---------------------------------------------------------------------------------------------------------------
# Hazards layer: disasters (Atlas Digital de Desastres / S2iD)
# ---------------------------------------------------------------------------------------------------------------

DISASTERS = config["disasters"]
DISASTERS_CSV = DATA / DISASTERS["dataset"] / DISASTERS["file"]


rule download_disasters:
    """Consolidated Atlas Digital de Desastres table (CSV, 1991-2025), kept in $DATA."""
    output:
        str(DISASTERS_CSV),
    params:
        url=DISASTERS["url"],
    log:
        "logs/download_disasters.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/development/download_http.py"


rule disasters_by_municipality:
    """Disaster records and people displaced per municipality and year."""
    input:
        csv=str(DISASTERS_CSV),
        coordinates="data/municipality_coordinates.tsv",
    output:
        "data/municipality_disasters.tsv",
    log:
        "logs/disasters_by_municipality.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/hazards/disasters_by_municipality.py"


rule spei_by_municipality:
    """Annual SPEI-12 summaries per municipality from the BR-DWGD monthly rainfall and ETo (area means)."""
    input:
        grids=CLIMATE_ZIP,
        municipalities="cache/ibge_municipalities.geojson",
        states="cache/ibge_states.geojson",
        coordinates="data/municipality_coordinates.tsv",
        mesh="scripts/geo/mesh.py",
        zonal="scripts/climate/zonal.py",
    output:
        "data/municipality_spei.tsv",
    params:
        geo="scripts/geo",
        normal=config["climate"]["normal"],
    log:
        "logs/spei_by_municipality.log",
    conda:
        "envs/spatial.yaml"
    script:
        "scripts/climate/spei_by_municipality.py"


rule heat_by_municipality:
    """Annual hot-day counts per municipality from the BR-DWGD daily Tmax (area-mean daily series)."""
    input:
        daily=str(DATA / CLIMATE["dataset"] / CLIMATE["daily_file"]),
        municipalities="cache/ibge_municipalities.geojson",
        states="cache/ibge_states.geojson",
        coordinates="data/municipality_coordinates.tsv",
        mesh="scripts/geo/mesh.py",
        zonal="scripts/climate/zonal.py",
    output:
        "data/municipality_heat.tsv",
    params:
        geo="scripts/geo",
        normal=config["climate"]["normal"],
        last_year=max(YEARS) + config["climate"]["window"],
    log:
        "logs/heat_by_municipality.log",
    conda:
        "envs/spatial.yaml"
    script:
        "scripts/climate/heat_by_municipality.py"


rule hazards_layer:
    """Disasters and drought (SPEI) per municipality and census year (window means)."""
    input:
        disasters="data/municipality_disasters.tsv",
        spei="data/municipality_spei.tsv",
        heat="data/municipality_heat.tsv",
        population="data/population_municipality_sex_age.tsv.gz",
        coordinates="data/municipality_coordinates.tsv",
        summary="scripts/exposome/layer_summary.py",
    output:
        layer="results/layer_hazards.tsv",
        variables="results/layer_hazards_variables.tsv",
    params:
        years=YEARS,
    log:
        "logs/hazards_layer.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/hazards_layer.py"


rule maps_correlation_matrix:
    """Spearman correlation between the mapped variables per census year: effect sizes, naive and spatial tests."""
    input:
        long="results/exposome_long.tsv",
        dictionary="results/exposome_dictionary.tsv",
        coordinates="data/municipality_coordinates.tsv",
        variables="scripts/exposome/map_variables.py",
    output:
        "results/maps_correlation_matrix.tsv",
    params:
        years=YEARS,
    log:
        "logs/maps_correlation_matrix.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/maps_correlation_matrix.py"


rule plot_population_pyramids:
    """Population pyramids (men / women by 5-year age group), Brazil and regions, one figure per census year."""
    input:
        population="data/population_municipality_sex_age.tsv.gz",
        regions="data/uf_regions.tsv",
        style="scripts/mortality/plot_style.py",
    output:
        table="results/population_pyramids.tsv",
        plots=expand("plots/population_pyramid_{year}.png", year=config["pyramids"]["years"]),
    log:
        "logs/plot_population_pyramids.log",
    conda:
        "envs/report.yaml"
    script:
        "scripts/population/plot_population_pyramids.py"


rule plot_altitude_map:
    """Map of Brazil: mean altitude of each municipality (WorldClim 30-arc-second cells inside the polygon)."""
    input:
        elevation="data/municipality_elevation.tsv",
        municipalities="cache/ibge_municipalities.geojson",
        states="cache/ibge_states.geojson",
        mesh="scripts/geo/mesh.py",
        outline="scripts/geo/outline.py",
        style="scripts/mortality/plot_style.py",
    output:
        "plots/altitude_municipality_map.png",
    log:
        "logs/plot_altitude_map.log",
    conda:
        "envs/report.yaml"
    script:
        "scripts/geo/plot_altitude_map.py"


def grid_layers(grid):
    """Exposome layers read by a map grid: its default layer plus the `layer` of any column."""
    g = config["maps"]["grids"][grid]
    return sorted({g["layer"]} | {c["layer"] for c in g["variables"] if isinstance(c, dict) and "layer" in c})


rule plot_grid_map:
    """Grid of municipal maps: census years (rows) x variables of one exposome layer (columns), config maps.grids."""
    wildcard_constraints:
        grid="|".join(config["maps"]["grids"]),
    input:
        layers=lambda w: [f"results/layer_{name}.tsv" for name in grid_layers(w.grid)],
        dictionaries=lambda w: [f"results/layer_{name}_variables.tsv" for name in grid_layers(w.grid)],
        population="data/population_municipality_sex_age.tsv.gz",
        area="data/municipality_area.tsv",
        municipalities="cache/ibge_municipalities.geojson",
        states="cache/ibge_states.geojson",
        mesh="scripts/geo/mesh.py",
        outline="scripts/geo/outline.py",
        classes="scripts/exposome/grid_classes.py",
        style="scripts/mortality/plot_style.py",
    output:
        "plots/{grid}_municipality_map.png",
    log:
        "logs/plot_grid_map_{grid}.log",
    conda:
        "envs/report.yaml"
    script:
        "scripts/exposome/plot_grid_map.py"


rule maps_data_excel:
    """Excel workbook of the data drawn on the municipal maps: one sheet per census year, one time-invariant sheet."""
    input:
        layers=lambda w: [f"results/layer_{n}.tsv" for n in sorted({l for g in config["maps"]["grids"] for l in grid_layers(g)})],
        dictionaries=lambda w: [f"results/layer_{n}_variables.tsv" for n in sorted({l for g in config["maps"]["grids"] for l in grid_layers(g)})],
        population="data/population_municipality_sex_age.tsv.gz",
        area="data/municipality_area.tsv",
        elevation="data/municipality_elevation.tsv",
        names="data/municipality_names.tsv",
        classes="scripts/exposome/grid_classes.py",
    output:
        "results/maps_data.xlsx",
    log:
        "logs/maps_data_excel.log",
    conda:
        "envs/excel.yaml"
    script:
        "scripts/exposome/maps_data_excel.py"


rule plot_maps_correlation:
    """Spearman correlation matrix of the variables drawn on the maps, one figure per census year."""
    input:
        table="results/maps_correlation_matrix.tsv",
        dictionary="results/exposome_dictionary.tsv",
        style="scripts/mortality/plot_style.py",
        variables="scripts/exposome/map_variables.py",
    output:
        plots=expand("plots/maps_correlation_{year}.png", year=YEARS),
        table="results/maps_correlation.tsv",
    params:
        years=YEARS,
    log:
        "logs/plot_maps_correlation.log",
    conda:
        "envs/report.yaml"
    script:
        "scripts/exposome/plot_maps_correlation.py"


rule maps_correlation_excel:
    """Excel workbook of the correlations between the mapped variables (same numbers, labels and asterisks as
    plots/maps_correlation_<year>.png)."""
    input:
        table="results/maps_correlation_matrix.tsv",
        dictionary="results/exposome_dictionary.tsv",
        subset="results/maps_correlation.tsv",
    output:
        "results/maps_correlation.xlsx",
    params:
        years=YEARS,
    log:
        "logs/maps_correlation_excel.log",
    conda:
        "envs/excel.yaml"
    script:
        "scripts/exposome/maps_correlation_excel.py"


rule maps_mfa:
    """Multiple factor analysis of the mapped variables per census year (map sets = groups), total / between /
    within states."""
    input:
        exposome="results/exposome_long.tsv",
        population="data/population_municipality_sex_age.tsv.gz",
        variables="scripts/exposome/map_variables.py",
        helpers="scripts/exposome/weighted_pca.py",
    output:
        eigenvalues="results/maps_mfa_eigenvalues.tsv",
        groups="results/maps_mfa_groups.tsv",
        loadings="results/maps_mfa_loadings.tsv",
        rv="results/maps_mfa_rv.tsv",
        scores="results/maps_mfa_scores.tsv",
    params:
        years=YEARS,
    log:
        "logs/maps_mfa.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/maps_mfa.py"


rule plot_maps_mfa:
    """Group summary of the MFA of the mapped variables (contributions, between-state share, RV)."""
    input:
        eigenvalues="results/maps_mfa_eigenvalues.tsv",
        groups="results/maps_mfa_groups.tsv",
        rv="results/maps_mfa_rv.tsv",
        variables="scripts/exposome/map_variables.py",
        style="scripts/mortality/plot_style.py",
    output:
        groups="plots/maps_mfa_groups.png",
    params:
        years=YEARS,
    log:
        "logs/plot_maps_mfa.log",
    conda:
        "envs/report.yaml"
    script:
        "scripts/exposome/plot_maps_mfa.py"

rule plot_maps_mfa_2d:
    """Scatter plots of the municipal MFA scores on Dim 1 x Dim 2: rows = census years, columns = total / between /
    within states (one 3 x 3 figure)."""
    input:
        eigenvalues="results/maps_mfa_eigenvalues.tsv",
        loadings="results/maps_mfa_loadings.tsv",
        scores="results/maps_mfa_scores.tsv",
        regions="data/uf_regions.tsv",
        style="scripts/mortality/plot_style.py",
    output:
        "plots/maps_mfa_scores_2d.png",
    params:
        years=YEARS,
    log:
        "logs/plot_maps_mfa_2d.log",
    conda:
        "envs/report.yaml"
    script:
        "scripts/exposome/plot_maps_mfa_2d.py"


# ---------------------------------------------------------------------------------------------------------------
# Outcomes: SIM mortality (neurodegenerative diseases) and the lagged exposome
# ---------------------------------------------------------------------------------------------------------------

OUT = config["outcomes"]
OUT_SPANS = OUT["map_periods"] + OUT["change"]["periods"] + [OUT["change"]["annual"]]
OUT_YEARS = list(range(min(int(p[0]) for p in OUT_SPANS), max(int(p[1]) for p in OUT_SPANS) + 1))


rule sim_multiple_cause_year:
    """Deaths of one SIM year with an outcome anywhere on the certificate (config outcomes, source any_mention), by
    municipality of residence x sex x 5-year age group."""
    wildcard_constraints:
        year="|".join(str(y) for y in OUT_YEARS),
    input:
        dbc=str(DATA / SIM["dataset"] / SIM["file"].replace("{year}", "{year}")),
        reader="scripts/development/dbc_reader.py",
    output:
        temp("data/neurodegenerative_diseases/sim_multiple_cause/{year}.tsv.gz"),
    log:
        "logs/neurodegenerative_diseases/sim_multiple_cause/{year}.log",
    conda:
        "envs/dbc.yaml"
    script:
        "scripts/mortality/sim_multiple_cause_by_municipality.py"


rule sim_certificate_year:
    """Death-certificate circumstances (place, certifier, medical assistance, autopsy) by municipality and the codes
    on the certificate lines of the outcome deaths, one SIM year."""
    input:
        dbc=str(DATA / SIM["dataset"] / SIM["file"].replace("{year}", "{year}")),
        reader="scripts/development/dbc_reader.py",
    output:
        circumstances=temp("data/sim_certificate/{year}.tsv.gz"),
        lines=temp("data/sim_certificate_lines/{year}.tsv.gz"),
    log:
        "logs/sim_certificate/{year}.log",
    conda:
        "envs/dbc.yaml"
    script:
        "scripts/mortality/sim_certificate_by_municipality.py"


rule sim_certificate:
    """All years of the death-certificate tables and a national summary."""
    input:
        circumstances=expand("data/sim_certificate/{year}.tsv.gz", year=SIM_YEARS),
        lines=expand("data/sim_certificate_lines/{year}.tsv.gz", year=SIM_YEARS),
    output:
        circumstances="data/neurodegenerative_diseases/sim_certificate.tsv.gz",
        lines="data/neurodegenerative_diseases/sim_certificate_lines.tsv.gz",
        summary="results/neurodegenerative_diseases/sim_certificate_summary.tsv",
    log:
        "logs/neurodegenerative_diseases/sim_certificate.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/mortality/sim_certificate_merge.py"


rule certificate_analysis:
    """Place of death, certifier, assistance and certificate lines of the neurodegenerative deaths (ages 60+)."""
    input:
        circumstances="data/neurodegenerative_diseases/sim_certificate.tsv.gz",
        lines="data/neurodegenerative_diseases/sim_certificate_lines.tsv.gz",
        regions="data/uf_regions.tsv",
        population="data/population_municipality_sex_age.tsv.gz",
        exposome="results/exposome_long.tsv",
        style="scripts/mortality/plot_style.py",
    output:
        indicators="results/neurodegenerative_diseases/certificate_indicators.tsv",
        fifths="results/neurodegenerative_diseases/certificate_fifths.tsv",
        lines="results/neurodegenerative_diseases/certificate_lines.tsv",
        municipality="data/neurodegenerative_diseases/certificate_municipality.tsv",
        figure="plots/neurodegenerative_diseases/certificate_indicators.png",
    log:
        "logs/neurodegenerative_diseases/certificate_analysis.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/mortality/certificate_analysis.py"


rule ceaf_treatment:
    """CEAF treated person-years: rates, O/E next to deaths and admissions, income fifths, correlations."""
    input:
        ceaf="data/neurodegenerative_diseases/ceaf_dispensing.tsv.gz",
        population="data/population_municipality_sex_age.tsv.gz",
        coordinates="data/municipality_coordinates.tsv",
        regions="data/uf_regions.tsv",
        exposome="results/exposome_long.tsv",
        deaths_annual="data/neurodegenerative_diseases/outcome_observed_expected_annual.tsv.gz",
        admissions_annual="data/neurodegenerative_diseases/admissions_observed_expected_annual.tsv.gz",
        style="scripts/mortality/plot_style.py",
    output:
        observed_expected="data/neurodegenerative_diseases/ceaf_observed_expected.tsv",
        rates="results/neurodegenerative_diseases/ceaf_rates.tsv",
        regions="results/neurodegenerative_diseases/ceaf_regions.tsv",
        fifths="results/neurodegenerative_diseases/ceaf_fifths.tsv",
        correlation="results/neurodegenerative_diseases/ceaf_correlation.tsv",
        figure="plots/neurodegenerative_diseases/ceaf_treatment.png",
    log:
        "logs/neurodegenerative_diseases/ceaf_treatment.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/outcomes/ceaf_treatment.py"


rule exwas_change_diagnosis:
    """Death change ExWAS refitted with certificate and CEAF treatment covariates."""
    input:
        observed_expected="data/neurodegenerative_diseases/outcome_observed_expected.tsv",
        registry="data/neurodegenerative_diseases/outcome_ill_defined_annual.tsv.gz",
        exposome="results/exposome_census_mean.tsv",
        coordinates="data/municipality_coordinates.tsv",
        variables="scripts/exposome/map_variables.py",
        design="scripts/outcomes/change_design.py",
        certificate="data/neurodegenerative_diseases/certificate_municipality.tsv",
        ceaf="data/neurodegenerative_diseases/ceaf_observed_expected.tsv",
        style="scripts/mortality/plot_style.py",
    output:
        table="results/neurodegenerative_diseases/exwas_change_diagnosis.tsv",
        covariates="results/neurodegenerative_diseases/exwas_change_diagnosis_covariates.tsv",
        summary="results/neurodegenerative_diseases/exwas_change_diagnosis_summary.tsv",
        figure="plots/neurodegenerative_diseases/exwas_change_diagnosis.png",
    params:
        source="deaths",
    log:
        "logs/neurodegenerative_diseases/exwas_change_diagnosis.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/outcomes/exwas_change_diagnosis.py"


rule sim_multiple_cause:
    """All years of the multiple-cause outcome counts in one table."""
    input:
        expand("data/neurodegenerative_diseases/sim_multiple_cause/{year}.tsv.gz", year=OUT_YEARS),
    output:
        "data/neurodegenerative_diseases/deaths_multiple_cause.tsv.gz",
    log:
        "logs/neurodegenerative_diseases/sim_multiple_cause.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/mortality/merge_multiple_cause.py"


rule outcome_definitions:
    """Outcome definitions with their category (neurodegenerative / mixed / non-degenerative)."""
    output:
        "results/neurodegenerative_diseases/outcome_definitions.tsv",
    log:
        "logs/neurodegenerative_diseases/outcome_definitions.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/outcomes/outcome_definitions.py"


PROJ = config["population_projection"]
APC_YEARS = list(range(int(OUT["apc"]["first_year"]), int(OUT["apc"]["last_year"]) + 1))


rule download_population_projection:
    """IBGE population projections, revision 2024 (states, sex, single ages to 90+), kept in $DATA."""
    output:
        str(DATA / PROJ["dataset"] / PROJ["file"]),
    params:
        url=PROJ["url"],
    log:
        "logs/download_population_projection.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/development/download_http.py"


rule population_projection_state:
    """IBGE projected population by state x sex x 5-year age group (to 90+), compared with POPSVS in the log."""
    input:
        xlsx=str(DATA / PROJ["dataset"] / PROJ["file"]),
        popsvs="data/population_municipality_sex_age.tsv.gz",
    output:
        "data/population_uf_sex_age_projection.tsv",
    log:
        "logs/population_projection_state.log",
    conda:
        "envs/excel.yaml"
    script:
        "scripts/population/population_projection_state.py"


rule sim_outcomes_state_age_year:
    """Deaths of one SIM year per outcome / reference series by state x sex x 5-year age group up to 90+."""
    wildcard_constraints:
        year="|".join(str(y) for y in APC_YEARS),
    input:
        dbc=str(DATA / SIM["dataset"] / SIM["file"].replace("{year}", "{year}")),
        reader="scripts/development/dbc_reader.py",
    output:
        temp("data/neurodegenerative_diseases/sim_state_age/{year}.tsv.gz"),
    log:
        "logs/neurodegenerative_diseases/sim_state_age/{year}.log",
    conda:
        "envs/dbc.yaml"
    script:
        "scripts/mortality/sim_outcomes_state_age.py"


rule sim_outcomes_state_age:
    """All years of the outcome deaths by state x sex x age group (to 90+) in one table."""
    input:
        expand("data/neurodegenerative_diseases/sim_state_age/{year}.tsv.gz", year=APC_YEARS),
    output:
        "data/neurodegenerative_diseases/deaths_state_sex_age.tsv.gz",
    log:
        "logs/neurodegenerative_diseases/sim_outcomes_state_age.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/mortality/merge_outcomes_state_age.py"


# ---------------------------------------------------------------------------------------------------------------
# Outcome analyses, run identically on two sources (user request 2026-12-06: "tudo o que foi feito para óbito deve ser
# feito para admissão e vice versa"): SIM deaths (config `outcomes`, rule names and files as before) and SIH/SUS
# admissions (config `admissions` over `outcomes`; rules admissions_<name>, files admissions_<file without outcome_>).
# The scripts take params.source (scripts/outcomes/source.py).
# ---------------------------------------------------------------------------------------------------------------
for SRC, SIN in OUT_SOURCES.items():
    P = lambda path, s=SRC: opath(path, s)  # noqa: E731

    rule:
        name: oname("outcome_observed_expected", SRC)
        # Observed and expected per municipality (outcomes.definitions; underlying cause / main diagnosis, any mention)
        # in each period of `map_periods` and `change`, and per year; registration adjuster per municipality-year.
        input:
            events=SIN["events"],
            multiple=SIN["multiple"],
            population="data/population_municipality_sex_age.tsv.gz",
            coordinates="data/municipality_coordinates.tsv",
            regions="data/uf_regions.tsv",
        output:
            observed_expected=P("data/neurodegenerative_diseases/outcome_observed_expected.tsv"),
            annual=P("data/neurodegenerative_diseases/outcome_observed_expected_annual.tsv.gz"),
            registry=P("data/neurodegenerative_diseases/outcome_ill_defined_annual.tsv.gz"),
            summary=P("results/neurodegenerative_diseases/outcome_summary.tsv"),
            rates=P("results/neurodegenerative_diseases/outcome_national_rates.tsv"),
        params:
            source=SRC,
        log:
            P("logs/neurodegenerative_diseases/outcome_observed_expected.log"),
        conda:
            "envs/timeseries.yaml"
        script:
            "scripts/outcomes/observed_expected.py"

    rule:
        name: oname("outcome_observed_expected_sex", SRC)
        # Observed and expected within one sex (national rates of that sex), for the sex-stratified analyses.
        wildcard_constraints:
            sex="male|female",
        input:
            events=SIN["events"],
            multiple=SIN["multiple"],
            population="data/population_municipality_sex_age.tsv.gz",
            coordinates="data/municipality_coordinates.tsv",
            regions="data/uf_regions.tsv",
        output:
            observed_expected=P("data/neurodegenerative_diseases/outcome_observed_expected_{sex}.tsv"),
            annual=P("data/neurodegenerative_diseases/outcome_observed_expected_annual_{sex}.tsv.gz"),
            registry=temp(P("data/neurodegenerative_diseases/outcome_ill_defined_annual_{sex}.tsv.gz")),
            summary=P("results/neurodegenerative_diseases/outcome_summary_{sex}.tsv"),
            rates=P("results/neurodegenerative_diseases/outcome_national_rates_{sex}.tsv"),
        params:
            sex="{sex}",
            source=SRC,
        log:
            P("logs/neurodegenerative_diseases/outcome_observed_expected_{sex}.log"),
        conda:
            "envs/timeseries.yaml"
        script:
            "scripts/outcomes/observed_expected.py"

    rule:
        name: oname("exwas_outcomes_change", SRC)
        # Exposome vs change of the outcomes between two periods (binomial; trend model removed 2026-12-06).
        input:
            observed_expected=P("data/neurodegenerative_diseases/outcome_observed_expected.tsv"),
            registry=P("data/neurodegenerative_diseases/outcome_ill_defined_annual.tsv.gz"),
            exposome="results/exposome_census_mean.tsv",
            coordinates="data/municipality_coordinates.tsv",
            variables="scripts/exposome/map_variables.py",
        output:
            P("results/neurodegenerative_diseases/exwas_outcomes_change.tsv"),
        params:
            source=SRC,
        log:
            P("logs/neurodegenerative_diseases/exwas_outcomes_change.log"),
        conda:
            "envs/timeseries.yaml"
        script:
            "scripts/outcomes/exwas_outcomes_change.py"

    rule:
        name: oname("exwas_outcomes_change_sex", SRC)
        # Change ExWAS within one sex (registration adjuster of both sexes).
        wildcard_constraints:
            sex="male|female",
        input:
            observed_expected=P("data/neurodegenerative_diseases/outcome_observed_expected_{sex}.tsv"),
            registry=P("data/neurodegenerative_diseases/outcome_ill_defined_annual.tsv.gz"),
            exposome="results/exposome_census_mean.tsv",
            coordinates="data/municipality_coordinates.tsv",
            variables="scripts/exposome/map_variables.py",
        output:
            P("results/neurodegenerative_diseases/exwas_outcomes_change_{sex}.tsv"),
        params:
            source=SRC,
        log:
            P("logs/neurodegenerative_diseases/exwas_outcomes_change_{sex}.log"),
        conda:
            "envs/timeseries.yaml"
        script:
            "scripts/outcomes/exwas_outcomes_change.py"

    rule:
        name: oname("plot_outcomes_change", SRC)
        # Heatmap of the change ExWAS (two periods).
        input:
            table=P("results/neurodegenerative_diseases/exwas_outcomes_change.tsv"),
            variables="scripts/exposome/map_variables.py",
            style="scripts/mortality/plot_style.py",
        output:
            change=P("plots/neurodegenerative_diseases/exwas_outcomes_change.png"),
        params:
            source=SRC,
        log:
            P("logs/neurodegenerative_diseases/plot_outcomes_change.log"),
        conda:
            "envs/report.yaml"
        script:
            "scripts/outcomes/plot_outcomes_change.py"

    rule:
        name: oname("exwas_outcomes_change_restricted", SRC)
        # Change ExWAS only in municipalities with < {pct}% ill-defined deaths in the initial period (registration quality).
        wildcard_constraints:
            pct=r"\d+",
        input:
            observed_expected=P("data/neurodegenerative_diseases/outcome_observed_expected.tsv"),
            registry=P("data/neurodegenerative_diseases/outcome_ill_defined_annual.tsv.gz"),
            quality="data/neurodegenerative_diseases/outcome_ill_defined_annual.tsv.gz",
            exposome="results/exposome_census_mean.tsv",
            coordinates="data/municipality_coordinates.tsv",
            variables="scripts/exposome/map_variables.py",
        output:
            P("results/neurodegenerative_diseases/exwas_outcomes_change_restricted_{pct}.tsv"),
        params:
            source=SRC,
            restrict="{pct}",
        log:
            P("logs/neurodegenerative_diseases/exwas_outcomes_change_restricted_{pct}.log"),
        conda:
            "envs/timeseries.yaml"
        script:
            "scripts/outcomes/exwas_outcomes_change.py"

    rule:
        name: oname("plot_outcomes_change_restricted", SRC)
        # Heatmap of the registration-restricted change ExWAS.
        wildcard_constraints:
            pct=r"\d+",
        input:
            table=P("results/neurodegenerative_diseases/exwas_outcomes_change_restricted_{pct}.tsv"),
            variables="scripts/exposome/map_variables.py",
            style="scripts/mortality/plot_style.py",
        output:
            change=P("plots/neurodegenerative_diseases/exwas_outcomes_change_restricted_{pct}.png"),
        params:
            source=SRC,
            restrict="{pct}",
        log:
            P("logs/neurodegenerative_diseases/plot_outcomes_change_restricted_{pct}.log"),
        conda:
            "envs/report.yaml"
        script:
            "scripts/outcomes/plot_outcomes_change.py"

    rule:
        name: oname("outcome_observed_expected_controls", SRC)
        # Observed and expected of the control outcomes (outcomes.negative_controls), same periods and adjuster.
        input:
            events=CONTROL_EVENTS[SRC],
            multiple=SIN["multiple"],
            population="data/population_municipality_sex_age.tsv.gz",
            coordinates="data/municipality_coordinates.tsv",
            regions="data/uf_regions.tsv",
        output:
            observed_expected=P("data/neurodegenerative_diseases/outcome_observed_expected_controls.tsv"),
            annual=temp(P("data/neurodegenerative_diseases/outcome_observed_expected_annual_controls.tsv.gz")),
            registry=P("data/neurodegenerative_diseases/outcome_ill_defined_annual_controls.tsv.gz"),
            summary=P("results/neurodegenerative_diseases/outcome_summary_controls.tsv"),
            rates=temp(P("results/neurodegenerative_diseases/outcome_national_rates_controls.tsv")),
        params:
            source=SRC,
            definitions=control_defs(SRC),
        log:
            P("logs/neurodegenerative_diseases/outcome_observed_expected_controls.log"),
        conda:
            "envs/timeseries.yaml"
        script:
            "scripts/outcomes/observed_expected.py"

    rule:
        name: oname("exwas_outcomes_change_controls", SRC)
        # Change ExWAS of the control outcomes.
        input:
            observed_expected=P("data/neurodegenerative_diseases/outcome_observed_expected_controls.tsv"),
            registry=P("data/neurodegenerative_diseases/outcome_ill_defined_annual_controls.tsv.gz"),
            exposome="results/exposome_census_mean.tsv",
            coordinates="data/municipality_coordinates.tsv",
            variables="scripts/exposome/map_variables.py",
        output:
            P("results/neurodegenerative_diseases/exwas_outcomes_change_controls.tsv"),
        params:
            source=SRC,
            definitions=control_defs(SRC),
        log:
            P("logs/neurodegenerative_diseases/exwas_outcomes_change_controls.log"),
        conda:
            "envs/timeseries.yaml"
        script:
            "scripts/outcomes/exwas_outcomes_change.py"

    rule:
        name: oname("exwas_change_nonlinear", SRC)
        # Spline vs linear exposure-response of the change ExWAS (outcomes.nonlinear).
        input:
            observed_expected=P("data/neurodegenerative_diseases/outcome_observed_expected.tsv"),
            registry=P("data/neurodegenerative_diseases/outcome_ill_defined_annual.tsv.gz"),
            exposome="results/exposome_census_mean.tsv",
            coordinates="data/municipality_coordinates.tsv",
            variables="scripts/exposome/map_variables.py",
            design="scripts/outcomes/change_design.py",
        output:
            table=P("results/neurodegenerative_diseases/exwas_outcomes_change_nonlinear.tsv"),
            curves=P("results/neurodegenerative_diseases/exwas_outcomes_change_nonlinear_curves.tsv"),
        params:
            source=SRC,
        log:
            P("logs/neurodegenerative_diseases/exwas_outcomes_change_nonlinear.log"),
        conda:
            "envs/timeseries.yaml"
        script:
            "scripts/outcomes/exwas_change_nonlinear.py"

    rule:
        name: oname("exwas_change_variance", SRC)
        # Variance of the change explained by the exposome, state and adjuster (outcomes.variance_explained).
        input:
            observed_expected=P("data/neurodegenerative_diseases/outcome_observed_expected.tsv"),
            registry=P("data/neurodegenerative_diseases/outcome_ill_defined_annual.tsv.gz"),
            exposome="results/exposome_census_mean.tsv",
            coordinates="data/municipality_coordinates.tsv",
            variables="scripts/exposome/map_variables.py",
            design="scripts/outcomes/change_design.py",
        output:
            P("results/neurodegenerative_diseases/exwas_outcomes_change_variance.tsv"),
        params:
            source=SRC,
        threads: 2
        log:
            P("logs/neurodegenerative_diseases/exwas_outcomes_change_variance.log"),
        conda:
            "envs/timeseries.yaml"
        script:
            "scripts/outcomes/exwas_change_variance.py"

    for MIX, MIXDEF, MIXOE, MIXREG in (
            ("", None, "outcome_observed_expected", "outcome_ill_defined_annual"),
            ("_controls", control_defs(SRC), "outcome_observed_expected_controls", "outcome_ill_defined_annual_controls")):
        rule:
            name: oname("exwas_change_mixtures" + MIX, SRC)
            # Quantile g-computation of exposure sets (outcomes.mixtures) in the change model.
            input:
                observed_expected=P(f"data/neurodegenerative_diseases/{MIXOE}.tsv"),
                registry=P(f"data/neurodegenerative_diseases/{MIXREG}.tsv.gz"),
                exposome="results/exposome_census_mean.tsv",
                coordinates="data/municipality_coordinates.tsv",
                variables="scripts/exposome/map_variables.py",
                design="scripts/outcomes/change_design.py",
            output:
                mixtures=P(f"results/neurodegenerative_diseases/exwas_outcomes_change_mixtures{MIX}.tsv"),
                weights=P(f"results/neurodegenerative_diseases/exwas_outcomes_change_mixture_weights{MIX}.tsv"),
            params:
                source=SRC,
                **({"definitions": MIXDEF} if MIXDEF else {}),
            log:
                P(f"logs/neurodegenerative_diseases/exwas_outcomes_change_mixtures{MIX}.log"),
            conda:
                "envs/timeseries.yaml"
            script:
                "scripts/outcomes/exwas_change_mixtures.py"

    rule:
        name: oname("plot_exwas_change_followup", SRC)
        # Exposure-response curves and variance explained of the change ExWAS.
        input:
            nonlinear=P("results/neurodegenerative_diseases/exwas_outcomes_change_nonlinear.tsv"),
            curves=P("results/neurodegenerative_diseases/exwas_outcomes_change_nonlinear_curves.tsv"),
            variance=P("results/neurodegenerative_diseases/exwas_outcomes_change_variance.tsv"),
            exwas=P("results/neurodegenerative_diseases/exwas_outcomes_change.tsv"),
            style="scripts/mortality/plot_style.py",
        output:
            curves=P("plots/neurodegenerative_diseases/exwas_outcomes_change_nonlinear.png"),
            variance=P("plots/neurodegenerative_diseases/exwas_outcomes_change_variance.png"),
        params:
            source=SRC,
        log:
            P("logs/neurodegenerative_diseases/plot_exwas_change_followup.log"),
        conda:
            "envs/report.yaml"
        script:
            "scripts/outcomes/plot_exwas_change_followup.py"

    rule:
        name: oname("plot_outcomes", SRC)
        # Quintile maps (empirical Bayes) of the standardised ratio of the outcomes by period.
        input:
            observed_expected=P("data/neurodegenerative_diseases/outcome_observed_expected.tsv"),
            summary=P("results/neurodegenerative_diseases/outcome_summary.tsv"),
            regions="data/uf_regions.tsv",
            municipalities="cache/ibge_municipalities.geojson",
            states="cache/ibge_states.geojson",
            mesh="scripts/geo/mesh.py",
            outline="scripts/geo/outline.py",
            classes="scripts/exposome/grid_classes.py",
            style="scripts/mortality/plot_style.py",
        output:
            maps=[P(f"plots/neurodegenerative_diseases/{s}.png") for s in OUT["smr_maps"]],
            quintiles=P("results/neurodegenerative_diseases/outcome_smr_quintiles.tsv"),
        params:
            source=SRC,
        log:
            P("logs/neurodegenerative_diseases/plot_outcomes.log"),
        conda:
            "envs/report.yaml"
        script:
            "scripts/outcomes/plot_outcomes.py"

    rule:
        name: oname("outcome_asr", SRC)
        # Yearly age-standardised rates (Segi) of the outcomes and reference series, Brazil and regions, by sex.
        input:
            events=SIN["events"],
            multiple=SIN["multiple"],
            population="data/population_municipality_sex_age.tsv.gz",
            standard=OUT["asr"]["standard"],
            regions="data/uf_regions.tsv",
        output:
            asr=P("results/neurodegenerative_diseases/asr_by_year.tsv"),
            excluded=P("results/neurodegenerative_diseases/asr_excluded.tsv"),
        params:
            source=SRC,
        log:
            P("logs/neurodegenerative_diseases/outcome_asr.log"),
        conda:
            "envs/timeseries.yaml"
        script:
            "scripts/outcomes/age_standardised_rates.py"

    rule:
        name: oname("outcome_joinpoint", SRC)
        # Joinpoint regression (BIC) of the yearly ASR per series x area x sex, with COVID-19 sensitivity scenarios.
        input:
            asr=P("results/neurodegenerative_diseases/asr_by_year.tsv"),
        output:
            segments=P("results/neurodegenerative_diseases/joinpoint_segments.tsv"),
            aapc=P("results/neurodegenerative_diseases/joinpoint_aapc.tsv"),
            fitted=P("results/neurodegenerative_diseases/joinpoint_fitted.tsv"),
            selection=P("results/neurodegenerative_diseases/joinpoint_model_selection.tsv"),
            sensitivity=P("results/neurodegenerative_diseases/joinpoint_sensitivity.tsv"),
        params:
            source=SRC,
        log:
            P("logs/neurodegenerative_diseases/outcome_joinpoint.log"),
        conda:
            "envs/timeseries.yaml"
        script:
            "scripts/outcomes/joinpoint.py"

    rule:
        name: oname("plot_outcome_joinpoint", SRC)
        # ASR with the joinpoint fit (series x sex, lines = Brazil and regions) and the AAPC forest plot.
        input:
            fitted=P("results/neurodegenerative_diseases/joinpoint_fitted.tsv"),
            segments=P("results/neurodegenerative_diseases/joinpoint_segments.tsv"),
            aapc=P("results/neurodegenerative_diseases/joinpoint_aapc.tsv"),
            style="scripts/mortality/plot_style.py",
        output:
            trends=P("plots/neurodegenerative_diseases/asr_joinpoint.png"),
            aapc=P("plots/neurodegenerative_diseases/joinpoint_aapc.png"),
        params:
            source=SRC,
        log:
            P("logs/neurodegenerative_diseases/plot_outcome_joinpoint.log"),
        conda:
            "envs/report.yaml"
        script:
            "scripts/outcomes/plot_joinpoint.py"

    rule:
        name: oname("outcome_smr_by_fifth", SRC)
        # Standardised ratio by population-weighted fifths of income and illiteracy (Brazil and within regions).
        input:
            observed_expected=P("data/neurodegenerative_diseases/outcome_observed_expected.tsv"),
            registry=P("data/neurodegenerative_diseases/outcome_ill_defined_annual.tsv.gz"),
            exposome="results/exposome_long.tsv",
            population="data/population_municipality_sex_age.tsv.gz",
            regions="data/uf_regions.tsv",
        output:
            groups=P("results/neurodegenerative_diseases/smr_by_fifth.tsv"),
            summary=P("results/neurodegenerative_diseases/smr_fifth_summary.tsv"),
        params:
            source=SRC,
        log:
            P("logs/neurodegenerative_diseases/outcome_smr_by_fifth.log"),
        conda:
            "envs/timeseries.yaml"
        script:
            "scripts/outcomes/smr_by_fifth.py"

    rule:
        name: oname("plot_outcome_smr_by_fifth", SRC)
        # Ratio by socioeconomic fifth (Brazil) and highest / lowest fifth ratio (Brazil and within regions).
        input:
            groups=P("results/neurodegenerative_diseases/smr_by_fifth.tsv"),
            summary=P("results/neurodegenerative_diseases/smr_fifth_summary.tsv"),
            style="scripts/mortality/plot_style.py",
        output:
            brazil=P("plots/neurodegenerative_diseases/smr_by_fifth.png"),
            regions=P("plots/neurodegenerative_diseases/smr_fifth_ratio_regions.png"),
        params:
            source=SRC,
        log:
            P("logs/neurodegenerative_diseases/plot_outcome_smr_by_fifth.log"),
        conda:
            "envs/report.yaml"
        script:
            "scripts/outcomes/plot_smr_by_fifth.py"

    rule:
        name: oname("outcome_sex_comparison", SRC)
        # Men vs women: ExWAS heterogeneity, regional ratio and municipal correlation, female / male ASR ratio.
        input:
            exwas_male=P("results/neurodegenerative_diseases/exwas_outcomes_change_male.tsv"),
            exwas_female=P("results/neurodegenerative_diseases/exwas_outcomes_change_female.tsv"),
            summary_male=P("results/neurodegenerative_diseases/outcome_summary_male.tsv"),
            summary_female=P("results/neurodegenerative_diseases/outcome_summary_female.tsv"),
            oe_male=P("data/neurodegenerative_diseases/outcome_observed_expected_male.tsv"),
            oe_female=P("data/neurodegenerative_diseases/outcome_observed_expected_female.tsv"),
            asr=P("results/neurodegenerative_diseases/asr_by_year.tsv"),
        output:
            exwas=P("results/neurodegenerative_diseases/exwas_sex_heterogeneity.tsv"),
            smr=P("results/neurodegenerative_diseases/smr_by_sex.tsv"),
            asr_ratio=P("results/neurodegenerative_diseases/asr_sex_ratio.tsv"),
        params:
            source=SRC,
        log:
            P("logs/neurodegenerative_diseases/outcome_sex_comparison.log"),
        conda:
            "envs/timeseries.yaml"
        script:
            "scripts/outcomes/sex_comparison.py"

    rule:
        name: oname("plot_outcome_sex_comparison", SRC)
        # Female / male ASR ratio over time and the ExWAS RR of women vs men.
        input:
            asr_ratio=P("results/neurodegenerative_diseases/asr_sex_ratio.tsv"),
            exwas=P("results/neurodegenerative_diseases/exwas_sex_heterogeneity.tsv"),
            style="scripts/mortality/plot_style.py",
        output:
            asr_ratio=P("plots/neurodegenerative_diseases/asr_sex_ratio.png"),
            exwas=P("plots/neurodegenerative_diseases/exwas_sex_comparison.png"),
        params:
            source=SRC,
        log:
            P("logs/neurodegenerative_diseases/plot_outcome_sex_comparison.log"),
        conda:
            "envs/report.yaml"
        script:
            "scripts/outcomes/plot_sex_comparison.py"

    rule:
        name: oname("outcome_apc", SRC)
        # Age-period-cohort models (net / local drifts, period and cohort RR, age curve) per series x area x sex.
        input:
            events=SIN["state_age"],
            population="data/population_uf_sex_age_projection.tsv",
            regions="data/uf_regions.tsv",
        output:
            summary=P("results/neurodegenerative_diseases/apc_summary.tsv"),
            local=P("results/neurodegenerative_diseases/apc_local_drifts.tsv"),
            cohort=P("results/neurodegenerative_diseases/apc_cohort_rr.tsv"),
            period=P("results/neurodegenerative_diseases/apc_period_rr.tsv"),
            age=P("results/neurodegenerative_diseases/apc_age_curve.tsv"),
        params:
            source=SRC,
        log:
            P("logs/neurodegenerative_diseases/outcome_apc.log"),
        conda:
            "envs/timeseries.yaml"
        script:
            "scripts/outcomes/apc_model.py"

    rule:
        name: oname("plot_outcome_apc", SRC)
        # APC figures: local drifts, period RR, cohort RR and age curve; areas (both sexes) and Brazil by sex.
        input:
            summary=P("results/neurodegenerative_diseases/apc_summary.tsv"),
            local=P("results/neurodegenerative_diseases/apc_local_drifts.tsv"),
            cohort=P("results/neurodegenerative_diseases/apc_cohort_rr.tsv"),
            period=P("results/neurodegenerative_diseases/apc_period_rr.tsv"),
            age=P("results/neurodegenerative_diseases/apc_age_curve.tsv"),
            style="scripts/mortality/plot_style.py",
        output:
            areas=P("plots/neurodegenerative_diseases/apc_effects.png"),
            sex=P("plots/neurodegenerative_diseases/apc_effects_sex.png"),
        params:
            source=SRC,
        log:
            P("logs/neurodegenerative_diseases/plot_outcome_apc.log"),
        conda:
            "envs/report.yaml"
        script:
            "scripts/outcomes/plot_apc.py"


rule sih_admissions_cause_controls:
    """Admission table of the control outcomes (main diagnoses with a control prefix; the rest summed into "*")."""
    input:
        expand("data/sih_admissions/{year}.tsv.gz", year=SIH_YEARS),
    output:
        CONTROL_EVENTS["admissions"],
    params:
        codes=[],
        prefixes=sorted({p for o in control_defs("admissions").values() for p in o["prefixes"] if p}),
    log:
        "logs/neurodegenerative_diseases/sih_admissions_cause_controls.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/hospital/sih_admissions_cause.py"


rule exwas_negative_controls:
    """Dementia and Alzheimer change ExWAS next to the control outcomes (deaths and SUS admissions)."""
    input:
        deaths="results/neurodegenerative_diseases/exwas_outcomes_change.tsv",
        deaths_controls="results/neurodegenerative_diseases/exwas_outcomes_change_controls.tsv",
        admissions="results/neurodegenerative_diseases/admissions_exwas_outcomes_change.tsv",
        admissions_controls="results/neurodegenerative_diseases/admissions_exwas_outcomes_change_controls.tsv",
        variables="scripts/exposome/map_variables.py",
        style="scripts/mortality/plot_style.py",
    output:
        table="results/neurodegenerative_diseases/exwas_negative_controls.tsv",
        rr="results/neurodegenerative_diseases/exwas_negative_controls_rr.tsv",
        figure="plots/neurodegenerative_diseases/exwas_negative_controls.png",
    params:
        cases=["dementia", "alzheimer"],
        controls=["stroke"] + list(config["outcomes"]["negative_controls"]),
    log:
        "logs/neurodegenerative_diseases/exwas_negative_controls.log",
    conda:
        "envs/report.yaml"
    script:
        "scripts/outcomes/negative_controls.py"


rule exwas_mixtures_summary:
    """Figure of the qgcomp mixtures of both sources (outcomes and control outcomes)."""
    input:
        deaths="results/neurodegenerative_diseases/exwas_outcomes_change_mixtures.tsv",
        deaths_controls="results/neurodegenerative_diseases/exwas_outcomes_change_mixtures_controls.tsv",
        admissions="results/neurodegenerative_diseases/admissions_exwas_outcomes_change_mixtures.tsv",
        admissions_controls="results/neurodegenerative_diseases/admissions_exwas_outcomes_change_mixtures_controls.tsv",
        deaths_weights="results/neurodegenerative_diseases/exwas_outcomes_change_mixture_weights.tsv",
        admissions_weights="results/neurodegenerative_diseases/admissions_exwas_outcomes_change_mixture_weights.tsv",
        style="scripts/mortality/plot_style.py",
    output:
        "plots/neurodegenerative_diseases/exwas_mixtures.png",
    params:
        weight_outcomes=["dementia", "alzheimer"],
    log:
        "logs/neurodegenerative_diseases/exwas_mixtures_summary.log",
    conda:
        "envs/report.yaml"
    script:
        "scripts/outcomes/plot_exwas_mixtures.py"


CONC_VERSIONS = ["all"] + [f"restricted_{x}" for x in config["outcomes"]["exwas"]["restrict_ill_defined"]]


def conc_table(source, version):
    base = "results/neurodegenerative_diseases/exwas_outcomes_change" + ("" if version == "all" else f"_{version}")
    return opath(base + ".tsv", source)


rule exwas_source_concordance:
    """Concordance of the change ExWAS between deaths and SUS admissions (all municipalities and restricted)."""
    input:
        deaths=[conc_table("deaths", v) for v in CONC_VERSIONS],
        admissions=[conc_table("admissions", v) for v in CONC_VERSIONS],
        style="scripts/mortality/plot_style.py",
    output:
        summary="results/neurodegenerative_diseases/exwas_source_concordance.tsv",
        pairs="results/neurodegenerative_diseases/exwas_source_concordance_pairs.tsv",
        figures=[f"plots/neurodegenerative_diseases/exwas_source_concordance{'' if v == 'all' else '_' + v}.png"
                 for v in CONC_VERSIONS],
    params:
        versions=CONC_VERSIONS,
    log:
        "logs/neurodegenerative_diseases/exwas_source_concordance.log",
    conda:
        "envs/report.yaml"
    script:
        "scripts/outcomes/source_concordance.py"


# ---------------------------------------------------------------------------------------------------------------
# Report (exploration mode, user decision 2026-12-04: not in `rule all`; built on request with
# `snakemake --use-conda reports/report.html`)
# ---------------------------------------------------------------------------------------------------------------

REPORT_FIGURES = (
    expand("plots/population_pyramid_{year}.png", year=config["pyramids"]["years"])
    + ["plots/altitude_municipality_map.png"]
    + expand("plots/{grid}_municipality_map.png", grid=config["maps"]["grids"])
    + expand("plots/maps_correlation_{year}.png", year=YEARS)
    + ["plots/maps_mfa_groups.png", "plots/maps_mfa_scores_2d.png"]
    + [f"plots/neurodegenerative_diseases/{s}.png" for s in config["outcomes"]["smr_maps"]]
    + [f"plots/neurodegenerative_diseases/admissions_{s.replace('outcome_', '')}.png" for s in config["outcomes"]["smr_maps"]]
    + [f"plots/neurodegenerative_diseases/{f}.png" for f in (
        "asr_joinpoint", "joinpoint_aapc", "admissions_asr_joinpoint", "apc_effects", "admissions_apc_effects",
        "smr_by_fifth", "smr_fifth_ratio_regions", "admissions_smr_by_fifth", "exwas_sex_comparison",
        "exwas_outcomes_change", "admissions_exwas_outcomes_change", "exwas_outcomes_change_restricted_10",
        "exwas_source_concordance", "exwas_negative_controls", "exwas_mixtures", "exwas_outcomes_change_nonlinear",
        "exwas_outcomes_change_variance", "ceaf_treatment", "certificate_indicators", "exwas_change_diagnosis")]
    + ["plots/births/birth_indicators_trend.png", "plots/births/birth_outcome_map.png",
       "plots/births/birth_outcome_map_more.png", "plots/births/births_exwas_change.png"]
)


rule session_info:
    """Python and package versions of the report environment."""
    output:
        "reports/sessionInfo.txt",
    log:
        "logs/session_info.log",
    conda:
        "envs/report.yaml"
    script:
        "scripts/report/session_info.py"


rule report:
    """Self-contained HTML report of the atlas: every step explained, figures embedded (reduced copies), numbers
    computed from the tables."""
    input:
        figures=REPORT_FIGURES,
        dictionary="results/exposome_dictionary.tsv",
        dictionary_years="results/exposome_dictionary_years.tsv",
        long="results/exposome_long.tsv",
        regions="data/uf_regions.tsv",
        names="data/municipality_names.tsv",
        pyramids="results/population_pyramids.tsv",
        maps_correlation="results/maps_correlation.tsv",
        maps_correlation_matrix="results/maps_correlation_matrix.tsv",
        mfa_eigenvalues="results/maps_mfa_eigenvalues.tsv",
        mfa_groups="results/maps_mfa_groups.tsv",
        mfa_loadings="results/maps_mfa_loadings.tsv",
        mfa_rv="results/maps_mfa_rv.tsv",
        pesticide_sources="results/pesticide_sources_comparison.tsv",
        outcome_tables=[f"results/neurodegenerative_diseases/{f}.tsv" for f in (
            "outcome_definitions", "outcome_summary", "admissions_summary", "joinpoint_aapc", "admissions_joinpoint_aapc",
            "asr_by_year", "apc_summary", "apc_local_drifts", "smr_fifth_summary", "admissions_smr_fifth_summary",
            "exwas_sex_heterogeneity", "admissions_exwas_sex_heterogeneity", "asr_sex_ratio", "exwas_outcomes_change",
            "admissions_exwas_outcomes_change", "exwas_outcomes_change_restricted_10",
            "exwas_outcomes_change_restricted_5", "exwas_source_concordance", "exwas_negative_controls",
            "exwas_negative_controls_rr", "exwas_outcomes_change_mixtures", "admissions_exwas_outcomes_change_mixtures",
            "exwas_outcomes_change_mixtures_controls", "exwas_outcomes_change_nonlinear",
            "exwas_outcomes_change_nonlinear_curves", "exwas_outcomes_change_variance",
            "admissions_exwas_outcomes_change_variance", "admissions_hospital_outcomes", "ceaf_fifths",
            "ceaf_correlation", "ceaf_rates", "exwas_change_diagnosis_summary", "exwas_change_diagnosis_covariates",
            "certificate_fifths", "certificate_lines")]
        + ["results/births/birth_outcome_summary.tsv", "results/births/births_exwas_change.tsv",
           "results/births/birth_indicators_by_year.tsv"],
        session="reports/sessionInfo.txt",
        config="config.yaml",
        envs=sorted(str(p) for p in Path("envs").glob("*.yaml")),
        builder="scripts/html_report.py",
        code=[
            "scripts/population/plot_population_pyramids.py",
            "scripts/geo/plot_altitude_map.py",
            "scripts/exposome/plot_grid_map.py",
            "scripts/exposome/plot_maps_correlation.py",
            "scripts/exposome/plot_maps_mfa.py",
            "scripts/exposome/plot_maps_mfa_2d.py",
            "scripts/outcomes/plot_outcomes.py",
            "scripts/outcomes/plot_outcomes_change.py",
            "scripts/outcomes/plot_joinpoint.py",
            "scripts/outcomes/plot_apc.py",
            "scripts/outcomes/plot_smr_by_fifth.py",
            "scripts/outcomes/plot_sex_comparison.py",
            "scripts/outcomes/source_concordance.py",
            "scripts/outcomes/negative_controls.py",
            "scripts/outcomes/plot_exwas_mixtures.py",
            "scripts/outcomes/plot_exwas_change_followup.py",
            "scripts/outcomes/ceaf_treatment.py",
            "scripts/mortality/certificate_analysis.py",
            "scripts/outcomes/exwas_change_diagnosis.py",
            "scripts/births/plot_birth_outcomes.py",
        ],
    output:
        "reports/report.html",
    params:
        max_width=2000,     # pixels of the embedded figure copies (the PNGs in plots/ are not changed)
    log:
        "logs/report.log",
    conda:
        "envs/report.yaml"
    script:
        "scripts/report/report.py"
