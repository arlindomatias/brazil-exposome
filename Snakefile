# Brazil exposome: cancer mortality in Brazil (DATASUS SIM, 1996-2024) and its municipal exposome.
# Rules are added one analysis step at a time; scripts live in scripts/<role>/.

import os
from pathlib import Path

configfile: "config.yaml"

DATA = Path(os.environ["DATA"])
DATABASE = DATA / config["input"]["dataset"] / config["input"]["database"]
ALL_CAUSES = DATA / config["input"]["dataset"] / config["input"]["all_causes"]
PAINEL_DIR = DATA / config["painel"]["dataset"] / "Dados"
PAINEL_FILES = sorted(PAINEL_DIR.glob("POBR*.dbc"))
S = "scripts/mortality"

POP = config["population"]
POP_ZIPS = [DATA / POP["dataset"] / "POPSVS" / f"POPSBR{y % 100:02d}.zip"
            for y in range(POP["first_year"], POP["last_year"] + 1)]

for f in (DATABASE, ALL_CAUSES):
    if not f.exists():
        raise FileNotFoundError(f"Input not found: {f}")


# The HTML report is NOT built by default (user decision 2026-12-04: results are being explored first; the
# final content of the report will be chosen later). `rule all` builds every table and figure the report would
# use; build the report on demand with `snakemake --use-conda reports/report.html`.
REPORT_PREFIXES = ("plots/", "results/", "data/", "reports/sessionInfo")


rule all:
    input:
        lambda w: [f for f in rules.report.input if str(f).startswith(REPORT_PREFIXES)],
        "data/municipality_coordinates.tsv",


rule deaths_by_year:
    """Yearly cancer deaths, total and per ICD-10 site, from the SQLite database."""
    input:
        db=DATABASE,
        sites="data/icd10_cancer_sites.tsv",
    output:
        total="results/deaths_by_year.tsv",
        by_site="results/deaths_by_year_site.tsv",
    log:
        "logs/deaths_by_year.log",
    conda:
        "envs/report.yaml"
    script:
        f"{S}/aggregate_by_year.py"


rule population:
    """Resident population per year x state x sex x single age (POPSVS), and the national total per year."""
    input:
        zips=POP_ZIPS,
    output:
        detail="data/population_uf_sex_age.tsv",
        total="results/population_by_year.tsv",
    log:
        "logs/population.log",
    conda:
        "envs/report.yaml"
    script:
        "scripts/population/aggregate_popsvs.py"


rule plot_deaths_by_year:
    """Line charts: total deaths per year (with population on a right axis), and the age-standardised rate per
    year of the most frequent sites."""
    input:
        total="results/deaths_by_year.tsv",
        population="results/population_by_year.tsv",
        by_site="results/deaths_by_year_site.tsv",
        asr="results/asr_by_year.tsv",
        style=f"{S}/plot_style.py",
    output:
        total="plots/deaths_by_year.png",
        by_site="plots/deaths_by_year_site.png",
    log:
        "logs/plot_deaths_by_year.log",
    conda:
        "envs/report.yaml"
    script:
        f"{S}/plot_deaths_by_year.py"


rule deaths_by_month:
    """Monthly cancer deaths from the SQLite database."""
    input:
        db=DATABASE,
    output:
        monthly="results/deaths_by_month.tsv",
        excluded="results/deaths_by_month_excluded.tsv",
    log:
        "logs/deaths_by_month.log",
    conda:
        "envs/report.yaml"
    script:
        f"{S}/aggregate_by_month.py"


rule cancer_by_region:
    """Cancer deaths per year for Brazil and each region, and their share of all deaths."""
    input:
        db=DATABASE,
        all_causes=ALL_CAUSES,
        ufs="data/uf_regions.tsv",
    output:
        "results/cancer_by_region_year.tsv",
    log:
        "logs/cancer_by_region.log",
    conda:
        "envs/report.yaml"
    script:
        f"{S}/aggregate_by_region.py"


rule age_standardised_rates:
    """Direct age-standardised cancer death rates per year x area x sex x site (2000-2024)."""
    input:
        db=DATABASE,
        population="data/population_uf_sex_age.tsv",
        ufs="data/uf_regions.tsv",
        standard=config["asr"]["standard"],
    output:
        asr="results/asr_by_year.tsv",
        excluded="results/asr_excluded.tsv",
    log:
        "logs/age_standardised_rates.log",
    conda:
        "envs/timeseries.yaml"
    script:
        f"{S}/age_standardised_rates.py"


rule plot_asr:
    """Crude vs age-standardised rate (Brazil, by sex) and age-standardised rate by region."""
    input:
        asr="results/asr_by_year.tsv",
        style=f"{S}/plot_style.py",
    output:
        crude_vs_asr="plots/asr_vs_crude.png",
        region="plots/asr_by_region.png",
    log:
        "logs/plot_asr.log",
    conda:
        "envs/timeseries.yaml"
    script:
        f"{S}/plot_asr.py"


rule joinpoint:
    """Joinpoint regression (APC per segment, AAPC) of the yearly age-standardised rates."""
    input:
        asr="results/asr_by_year.tsv",
    output:
        segments="results/joinpoint_segments.tsv",
        aapc="results/joinpoint_aapc.tsv",
        fitted="results/joinpoint_fitted.tsv",
        selection="results/joinpoint_model_selection.tsv",
        sensitivity="results/joinpoint_sensitivity.tsv",
    log:
        "logs/joinpoint.log",
    conda:
        "envs/timeseries.yaml"
    script:
        f"{S}/joinpoint.py"


rule plot_joinpoint:
    """Observed and fitted joinpoint trends per site x sex, and AAPC with 95% CI."""
    input:
        fitted="results/joinpoint_fitted.tsv",
        segments="results/joinpoint_segments.tsv",
        aapc="results/joinpoint_aapc.tsv",
        sensitivity="results/joinpoint_sensitivity.tsv",
        style=f"{S}/plot_style.py",
    output:
        trends="plots/joinpoint_trends.png",
        aapc="plots/joinpoint_aapc.png",
        sensitivity="plots/joinpoint_sensitivity.png",
    log:
        "logs/plot_joinpoint.log",
    conda:
        "envs/timeseries.yaml"
    script:
        f"{S}/plot_joinpoint.py"


rule stl_decomposition:
    """STL decomposition (trend + season + remainder) of monthly cancer deaths, cancer deaths per day and
    deaths of all causes per day."""
    input:
        monthly="results/deaths_by_month.tsv",
        all_causes=ALL_CAUSES,
    output:
        components="results/stl_monthly.tsv",
        by_month="results/stl_seasonal_by_month.tsv",
        summary="results/stl_summary.tsv",
        ljungbox="results/stl_ljungbox.tsv",
    log:
        "logs/stl_decomposition.log",
    conda:
        "envs/timeseries.yaml"
    script:
        f"{S}/stl_decomposition.py"


rule plot_stl:
    """Four-panel STL decomposition of monthly deaths, and seasonal effect per month (count vs per day)."""
    input:
        components="results/stl_monthly.tsv",
        by_month="results/stl_seasonal_by_month.tsv",
        immediate="results/immediate_cause_seasonal.tsv",
        style=f"{S}/plot_style.py",
    output:
        decomposition="plots/stl_decomposition.png",
        seasonal="plots/stl_seasonal_by_month.png",
    log:
        "logs/plot_stl.log",
    conda:
        "envs/timeseries.yaml"
    script:
        f"{S}/plot_stl.py"


rule download_municipality_mesh:
    """IBGE municipality and state boundaries (GeoJSON) for the maps; downloaded once into cache/."""
    output:
        municipalities="cache/ibge_municipalities.geojson",
        states="cache/ibge_states.geojson",
    log:
        "logs/download_municipality_mesh.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/geo/download_ibge_mesh.py"


rule municipality_centroids:
    """Mean latitude/longitude of each municipality: centroid of its IBGE boundary polygon."""
    input:
        municipalities="cache/ibge_municipalities.geojson",
        states="cache/ibge_states.geojson",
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


rule municipality_asr:
    """Age-standardised cancer death rate per municipality for the map years (both sexes)."""
    input:
        db=DATABASE,
        zips=[DATA / POP["dataset"] / "POPSVS" / f"POPSBR{y % 100:02d}.zip" for y in config["map"]["years"]],
        standard=config["asr"]["standard"],
        reader="scripts/population/popsvs.py",
    output:
        asr="results/asr_municipality.tsv",
        excluded="results/asr_municipality_excluded.tsv",
        ages="data/municipality_deaths_pop_age.tsv",
    params:
        popdir="scripts/population",
    log:
        "logs/municipality_asr.log",
    conda:
        "envs/timeseries.yaml"
    script:
        f"{S}/municipality_asr.py"


rule plot_asr_map:
    """Side-by-side choropleth maps of the municipal age-standardised rate in the first and last map year."""
    input:
        asr="results/asr_municipality.tsv",
        municipalities="cache/ibge_municipalities.geojson",
        states="cache/ibge_states.geojson",
        style=f"{S}/plot_style.py",
        mesh="scripts/geo/mesh.py",
    output:
        "plots/asr_municipality_map.png",
    log:
        "logs/plot_asr_map.log",
    conda:
        "envs/timeseries.yaml"
    script:
        f"{S}/plot_asr_map.py"


INCOME_YEARS = list(config["income"]["sources"])


rule download_income:
    """Municipal household income per capita (Ipeadata / IBGE SIDRA APIs); downloaded once into cache/."""
    output:
        [f"cache/income_municipality_{y}.json" for y in INCOME_YEARS],
    log:
        "logs/download_income.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/income/download_income.py"


rule income_municipality:
    """Mean (and 2022 median) household income per capita per municipality and census year."""
    input:
        [f"cache/income_municipality_{y}.json" for y in INCOME_YEARS],
    output:
        "data/income_municipality.tsv",
    log:
        "logs/income_municipality.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/income/income_by_municipality.py"


ATLAS_CODES = sorted({c for v in config["exposome"]["atlas"].values() for c in v.get("ratio", [v.get("code")])})


rule download_atlas_series:
    """One Atlas do Desenvolvimento Humano series (Ipeadata API) for the exposome matrix; cached in cache/atlas/."""
    output:
        "cache/atlas/{code}.json",
    params:
        url=lambda w: config["exposome"]["url"].format(code=w.code),
    log:
        "logs/download_atlas_series/{code}.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/development/download_ipeadata.py"


rule certificate_indicators:
    """Per municipality: % of cancer deaths in hospital and % with unspecified site (death certificates)."""
    input:
        db=DATABASE,
    output:
        "data/municipality_certificate_indicators.tsv",
    log:
        "logs/certificate_indicators.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/certificate_indicators.py"


rule exposome_matrix:
    """Municipal exposome matrix: Atlas DH, density, PM2.5, land use, climate, certificate indicators; summaries."""
    input:
        atlas=expand("cache/atlas/{code}.json", code=ATLAS_CODES),
        coordinates="data/municipality_coordinates.tsv",
        popsvs=[DATA / POP["dataset"] / "POPSVS" / f"POPSBR{int(y) % 100:02d}.zip"
                for y in config["exposome"]["years"]],
        reader="scripts/population/popsvs.py",
        climate="results/climate_municipality.tsv",
        certificate="data/municipality_certificate_indicators.tsv",
        pm25="data/municipality_pm25.tsv",
        land_cover="data/municipality_land_cover.tsv",
    output:
        long="data/exposome_long.tsv",
        matrix="results/exposome_matrix.tsv",
        variables="results/exposome_variables.tsv",
    params:
        atlas_dir="cache/atlas",
        popdir="scripts/population",
        census_years=[int(y) for y in config["exposome"]["years"]],
    log:
        "logs/exposome_matrix.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/exposome_matrix.py"


rule exposome_correlation:
    """Exposome correlations, national and within states; Dutilleul's test (effective sample size)."""
    input:
        matrix="results/exposome_matrix.tsv",
        variables="results/exposome_variables.tsv",
        coordinates="data/municipality_coordinates.tsv",
    output:
        national="results/exposome_correlation.tsv",
        within_state="results/exposome_correlation_within_state.tsv",
        tests="results/exposome_correlation_tests.tsv",
    log:
        "logs/exposome_correlation.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/exposome_correlation.py"


rule municipality_site_expected:
    """Observed and expected (indirect age-sex standardisation) cancer deaths per municipality and site."""
    input:
        db=DATABASE,
        zips=[DATA / POP["dataset"] / "POPSVS" / f"POPSBR{y % 100:02d}.zip"
              for y in range(config["exwas"]["years"][0], config["exwas"]["years"][1] + 1)],
        reader="scripts/population/popsvs.py",
    output:
        table="data/municipality_site_observed_expected.tsv",
        excluded="results/exwas_excluded.tsv",
    params:
        popdir="scripts/population",
    log:
        "logs/municipality_site_expected.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/municipality_site_expected.py"


rule exwas:
    """ExWAS: negative binomial per site x exposure (crude; adjusted for registration + state), Moran's I."""
    input:
        observed="data/municipality_site_observed_expected.tsv",
        matrix="results/exposome_matrix.tsv",
        variables="results/exposome_variables.tsv",
        coordinates="data/municipality_coordinates.tsv",
    output:
        table="results/exwas.tsv",
        moran="results/exwas_moran.tsv",
    log:
        "logs/exwas.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/exwas.py"


rule plot_exwas:
    """ExWAS heatmap: rate ratio per SD by site and exposure, crude and adjusted."""
    input:
        table="results/exwas.tsv",
        variables="results/exposome_variables.tsv",
        style=f"{S}/plot_style.py",
    output:
        "plots/exwas_heatmap.png",
    log:
        "logs/plot_exwas.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/plot_exwas.py"


rule mixture_qgcomp:
    """Mixture model: quantile g-computation of the deprivation exposures, per cancer site."""
    input:
        observed="data/municipality_site_observed_expected.tsv",
        matrix="results/exposome_matrix.tsv",
        variables="results/exposome_variables.tsv",
    output:
        table="results/mixture_qgcomp.tsv",
        weights="results/mixture_weights.tsv",
    log:
        "logs/mixture_qgcomp.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/mixture_qgcomp.py"


rule plot_mixture:
    """Quantile g-computation: joint effect per site (forest plot) and exposure weights (heatmap)."""
    input:
        table="results/mixture_qgcomp.tsv",
        weights="results/mixture_weights.tsv",
        variables="results/exposome_variables.tsv",
        style=f"{S}/plot_style.py",
    output:
        "plots/mixture_qgcomp.png",
    log:
        "logs/plot_mixture.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/plot_mixture.py"


PM25_GRIDS = [DATA / config["pm25"]["dataset"] / config["pm25"]["file"].format(year=y) for y in config["pm25"]["years"]]
LAND_COVER_ZIP = DATA / config["land_cover"]["dataset"] / config["land_cover"]["file"]


rule download_pm25:
    """Annual satellite PM2.5 grids (ACAG SatPM V6.GL.03, 0.01 degree, South America; heavy: stored under $DATA)."""
    output:
        PM25_GRIDS,
    log:
        "logs/download_pm25.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/download_pm25.py"


rule pm25_by_municipality:
    """Mean annual PM2.5 of the grid cells inside each municipality."""
    input:
        grids=PM25_GRIDS,
        municipalities="cache/ibge_municipalities.geojson",
        states="cache/ibge_states.geojson",
        coordinates="data/municipality_coordinates.tsv",
        mesh="scripts/geo/mesh.py",
    output:
        "data/municipality_pm25.tsv",
    params:
        geo=str(Path(workflow.basedir).parent / "scripts" / "geo"),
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
    log:
        "logs/download_mapbiomas.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/download_mapbiomas.py"


rule land_cover_by_municipality:
    """Share of each municipality's area in the configured land cover groups."""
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


rule plot_air_land_map:
    """2 x 3 municipality maps: PM2.5 and five land cover groups."""
    input:
        pm25="data/municipality_pm25.tsv",
        land_cover="data/municipality_land_cover.tsv",
        municipalities="cache/ibge_municipalities.geojson",
        states="cache/ibge_states.geojson",
        style=f"{S}/plot_style.py",
        mesh="scripts/geo/mesh.py",
    output:
        "plots/air_land_cover_map.png",
    log:
        "logs/plot_air_land_map.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/plot_air_land_map.py"


rule smr_municipality:
    """SMR per municipality and cancer site (exact Poisson CI) and its national empirical Bayes smoothing."""
    input:
        "data/municipality_site_observed_expected.tsv",
    output:
        table="results/smr_municipality.tsv",
        summary="results/smr_summary.tsv",
    log:
        "logs/smr_municipality.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/smr_municipality.py"


rule plot_smr_map:
    """SMR maps per cancer site, raw and smoothed."""
    input:
        table="results/smr_municipality.tsv",
        summary="results/smr_summary.tsv",
        municipalities="cache/ibge_municipalities.geojson",
        states="cache/ibge_states.geojson",
        style=f"{S}/plot_style.py",
        mesh="scripts/geo/mesh.py",
    output:
        raw="plots/smr_municipality_map.png",
        eb="plots/smr_municipality_map_eb.png",
    log:
        "logs/plot_smr_map.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/plot_smr_map.py"


rule neighbour_graph:
    """Queen-contiguity graph of the municipalities (islands and separate components linked to the nearest)."""
    input:
        municipalities="cache/ibge_municipalities.geojson",
    output:
        "data/municipality_neighbours.tsv",
    log:
        "logs/neighbour_graph.log",
    conda:
        "envs/inla.yaml"
    script:
        "scripts/exposome/neighbour_graph.R"


import re as _re

BKMR_SLUG = {_re.sub(r"[^a-z0-9]+", "_", s.lower()).strip("_"): s for s in config["bkmr"]["sites"]}
BKMR_TABLES = ["pips", "overall", "singvar", "univar", "trace", "info"]


rule bkmr_site:
    """BKMR of one cancer site (log SMR) on the deprivation mixture; R package bkmr (CRAN, fixed version)."""
    input:
        observed="data/municipality_site_observed_expected.tsv",
        matrix="results/exposome_matrix.tsv",
        variables="results/exposome_variables.tsv",
    output:
        **{t: f"data/bkmr/{{slug}}_{t}.tsv" for t in BKMR_TABLES},
    params:
        site=lambda w: BKMR_SLUG[w.slug],
    log:
        "logs/bkmr/{slug}.log",
    threads: 1
    conda:
        "envs/bkmr.yaml"
    script:
        "scripts/exposome/bkmr_site.R"


BYM2_SLUG = {_re.sub(r"[^a-z0-9]+", "_", s.lower()).strip("_"): s for s in config["asr"]["sites"]}


rule exwas_bym2_site:
    """Spatial ExWAS of one site: BYM2 Poisson models (R-INLA), null + one per exposure."""
    input:
        observed="data/municipality_site_observed_expected.tsv",
        matrix="results/exposome_matrix.tsv",
        variables="results/exposome_variables.tsv",
        graph="data/municipality_neighbours.tsv",
    output:
        "data/bym2/{slug}.tsv",
    params:
        site=lambda w: BYM2_SLUG[w.slug],
    log:
        "logs/bym2/{slug}.log",
    threads: config["bym2"]["threads"]
    conda:
        "envs/inla.yaml"
    script:
        "scripts/exposome/exwas_bym2.R"


rule exwas_bym2_collect:
    """Collect the BYM2 ExWAS tables; join the non-spatial ExWAS estimates for comparison."""
    input:
        sites=expand("data/bym2/{slug}.tsv", slug=BYM2_SLUG),
        exwas="results/exwas.tsv",
        variables="results/exposome_variables.tsv",
    output:
        "results/exwas_bym2.tsv",
    log:
        "logs/exwas_bym2_collect.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/exwas_bym2_collect.py"


rule plot_exwas_bym2:
    """BYM2 ExWAS heatmap and comparison with the non-spatial ExWAS."""
    input:
        table="results/exwas_bym2.tsv",
        variables="results/exposome_variables.tsv",
        style=f"{S}/plot_style.py",
    output:
        heatmap="plots/exwas_bym2_heatmap.png",
        scatter="plots/exwas_bym2_vs_nb.png",
    log:
        "logs/plot_exwas_bym2.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/plot_exwas_bym2.py"


rule plot_exwas_replication:
    """Replication across regions: heatmap of replicated associations and forest plot of the marked ones."""
    input:
        replication="results/exwas_replication.tsv",
        regions="results/exwas_region.tsv",
        variables="results/exposome_variables.tsv",
        style=f"{S}/plot_style.py",
    output:
        heatmap="plots/exwas_replication_heatmap.png",
        forest="plots/exwas_replication_forest.png",
    log:
        "logs/plot_exwas_replication.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/plot_exwas_replication.py"


rule variance_explained:
    """Share of municipal mortality variation explained by exposures, the exposome, state and certificate (NB2, CV)."""
    input:
        observed="data/municipality_site_observed_expected.tsv",
        matrix="results/exposome_matrix.tsv",
        variables="results/exposome_variables.tsv",
    output:
        table="results/variance_explained.tsv",
    log:
        "logs/variance_explained.log",
    threads: 6
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/variance_explained.py"


rule plot_variance_explained:
    """Variance explained: predictor sets and domains per site; heatmap of single exposures."""
    input:
        table="results/variance_explained.tsv",
        variables="results/exposome_variables.tsv",
        style=f"{S}/plot_style.py",
    output:
        overview="plots/variance_explained.png",
        single="plots/variance_explained_single.png",
    log:
        "logs/plot_variance_explained.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/plot_variance_explained.py"


rule exwas_site_similarity:
    """Shared architecture: correlation and clustering of the sites' ExWAS profiles (NB and BYM2)."""
    input:
        nb="results/exwas.tsv",
        bym2="results/exwas_bym2.tsv",
        variables="results/exposome_variables.tsv",
    output:
        similarity="results/exwas_site_similarity.tsv",
        clusters="results/exwas_site_clusters.tsv",
        shared="results/exwas_shared_exposures.tsv",
    log:
        "logs/exwas_site_similarity.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/exwas_site_similarity.py"


rule plot_exwas_site_similarity:
    """Heatmaps of the similarity between the sites' ExWAS profiles, in the BYM2 clustering order."""
    input:
        similarity="results/exwas_site_similarity.tsv",
        clusters="results/exwas_site_clusters.tsv",
        style=f"{S}/plot_style.py",
    output:
        "plots/exwas_site_similarity.png",
    log:
        "logs/plot_exwas_site_similarity.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/plot_exwas_site_similarity.py"


rule exwas_nonlinear:
    """Non-linear exposure-response: spline vs linear term in the adjusted NB ExWAS (delta AIC, curves)."""
    input:
        observed="data/municipality_site_observed_expected.tsv",
        matrix="results/exposome_matrix.tsv",
        variables="results/exposome_variables.tsv",
    output:
        table="results/exwas_nonlinear.tsv",
        curves="results/exwas_nonlinear_curves.tsv",
    log:
        "logs/exwas_nonlinear.log",
    threads: 6
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/exwas_nonlinear.py"


rule plot_exwas_nonlinear:
    """Delta AIC heatmap and exposure-response small multiples."""
    input:
        table="results/exwas_nonlinear.tsv",
        curves="results/exwas_nonlinear_curves.tsv",
        variables="results/exposome_variables.tsv",
        style=f"{S}/plot_style.py",
    output:
        heatmap="plots/exwas_nonlinear_heatmap.png",
        curves="plots/exwas_nonlinear_curves.png",
    log:
        "logs/plot_exwas_nonlinear.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/plot_exwas_nonlinear.py"


CHANGE_ZIP_YEARS = sorted(set(config["change"]["exposure_years"]) | {
    y for p in config["change"]["periods"] for y in range(p[0], p[1] + 1)})


rule change_observed_expected:
    """Change design: observed/expected cancer deaths and certificate indicators per municipality x period."""
    input:
        db=DATABASE,
        zips=[DATA / POP["dataset"] / "POPSVS" / f"POPSBR{y % 100:02d}.zip" for y in CHANGE_ZIP_YEARS],
        reader="scripts/population/popsvs.py",
    output:
        table="data/change_observed_expected.tsv",
        certificate="data/change_municipality_period.tsv",
        census="data/change_census_population.tsv",
        excluded="results/exwas_change_excluded.tsv",
    params:
        popdir="scripts/population",
        zip_years=CHANGE_ZIP_YEARS,
    log:
        "logs/change_observed_expected.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/change_observed_expected.py"


rule exwas_change:
    """Change design: conditional Poisson of the change in SMR on the change in each exposure 2000 -> 2010."""
    input:
        observed="data/change_observed_expected.tsv",
        certificate="data/change_municipality_period.tsv",
        census="data/change_census_population.tsv",
        long="data/exposome_long.tsv",
        variables="results/exposome_variables.tsv",
        coordinates="data/municipality_coordinates.tsv",
        cross="results/exwas.tsv",
    output:
        table="results/exwas_change.tsv",
        exposures="results/exposome_change.tsv",
    log:
        "logs/exwas_change.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/exwas_change.py"


rule plot_exwas_change:
    """Change-design heatmap and comparison with the cross-sectional ExWAS."""
    input:
        table="results/exwas_change.tsv",
        exposures="results/exposome_change.tsv",
        variables="results/exposome_variables.tsv",
        style=f"{S}/plot_style.py",
    output:
        heatmap="plots/exwas_change_heatmap.png",
        versus="plots/exwas_change_vs_cross.png",
    log:
        "logs/plot_exwas_change.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/plot_exwas_change.py"


rule database_schema:
    """Data model diagram from docs/database.dbml; fails if the DBML columns differ from the files."""
    input:
        dbml="docs/database.dbml",
        tables=lambda w: _dbml_files(),
    output:
        "plots/database_schema.png",
    log:
        "logs/database_schema.log",
    conda:
        "envs/report.yaml"
    script:
        "scripts/docs/plot_dbml.py"


def _dbml_files():
    """Repository files named in the table Notes of docs/database.dbml (inputs of database_schema)."""
    notes = _re.findall(r"Note:\s*'file:\s*([^;']+)", open("docs/database.dbml").read())
    return [p.strip() for p in notes if not p.strip().startswith("$DATA")]


REGION_SLUG = {_re.sub(r"[^a-z0-9]+", "_", r.lower()).strip("_"): r for r in config["replication"]["regions"]}


rule exwas_bym2_region:
    """BYM2 ExWAS of one site refitted within one region (replication sample)."""
    input:
        observed="data/municipality_site_observed_expected.tsv",
        matrix="results/exposome_matrix.tsv",
        variables="results/exposome_variables.tsv",
        graph="data/municipality_neighbours.tsv",
        regions="data/uf_regions.tsv",
        coordinates="data/municipality_coordinates.tsv",
    output:
        "data/bym2_region/{region}_{slug}.tsv",
    params:
        site=lambda w: BYM2_SLUG[w.slug],
        region=lambda w: REGION_SLUG[w.region],
    wildcard_constraints:
        region="|".join(REGION_SLUG),
    log:
        "logs/bym2_region/{region}_{slug}.log",
    threads: config["replication"]["threads"]
    conda:
        "envs/inla.yaml"
    script:
        "scripts/exposome/exwas_bym2_region.R"


rule exwas_replication:
    """Replication of the national BYM2 ExWAS across regions: counts, random-effects meta-analysis, I2."""
    input:
        regions=expand("data/bym2_region/{region}_{slug}.tsv", region=REGION_SLUG, slug=BYM2_SLUG),
        national="results/exwas_bym2.tsv",
        variables="results/exposome_variables.tsv",
    output:
        regions="results/exwas_region.tsv",
        replication="results/exwas_replication.tsv",
    log:
        "logs/exwas_replication.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/exwas_replication.py"


rule bkmr_collect:
    """Collect the per-site BKMR tables into one table per kind."""
    input:
        expand("data/bkmr/{slug}_{table}.tsv", slug=BKMR_SLUG, table=BKMR_TABLES),
    output:
        **{t: f"results/bkmr_{t}.tsv" for t in BKMR_TABLES},
    params:
        slugs=list(BKMR_SLUG),
    log:
        "logs/bkmr_collect.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/bkmr_collect.py"


rule plot_bkmr:
    """BKMR figures: overall effect + inclusion probabilities, single-exposure effects, exposure-response curves."""
    input:
        **{t: f"results/bkmr_{t}.tsv" for t in ["overall", "pips", "singvar", "univar", "info"]},
        variables="results/exposome_variables.tsv",
        style=f"{S}/plot_style.py",
    output:
        overall="plots/bkmr_overall_pip.png",
        single="plots/bkmr_single_variable.png",
        univariate="plots/bkmr_univariate.png",
    log:
        "logs/plot_bkmr.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/plot_bkmr.py"


rule plot_exposome:
    """Correlation heatmaps of the municipal exposome (national, within states), variables grouped by domain."""
    input:
        variables="results/exposome_variables.tsv",
        national="results/exposome_correlation.tsv",
        within_state="results/exposome_correlation_within_state.tsv",
        tests="results/exposome_correlation_tests.tsv",
        style=f"{S}/plot_style.py",
    output:
        national="plots/exposome_correlation.png",
        within_state="plots/exposome_correlation_within_state.png",
    log:
        "logs/plot_exposome.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/exposome/plot_exposome.py"


rule download_life_expectancy:
    """Life expectancy at birth per municipality (Atlas DH via the Ipeadata API); downloaded once into cache/."""
    output:
        "cache/life_expectancy_municipality.json",
    params:
        url=config["life_expectancy"]["url"],
    log:
        "logs/download_life_expectancy.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/development/download_ipeadata.py"


rule life_expectancy_municipality:
    """Life expectancy at birth per municipality for the configured census years, and a summary."""
    input:
        "cache/life_expectancy_municipality.json",
    output:
        municipality="data/life_expectancy_municipality.tsv",
        summary="results/life_expectancy_summary.tsv",
    log:
        "logs/life_expectancy_municipality.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/development/life_expectancy_by_municipality.py"


rule plot_life_expectancy_map:
    """Side-by-side municipality maps of life expectancy at birth (fixed classes)."""
    input:
        municipality="data/life_expectancy_municipality.tsv",
        summary="results/life_expectancy_summary.tsv",
        municipalities="cache/ibge_municipalities.geojson",
        states="cache/ibge_states.geojson",
        style=f"{S}/plot_style.py",
        mesh="scripts/geo/mesh.py",
    output:
        "plots/life_expectancy_municipality_map.png",
    log:
        "logs/plot_life_expectancy_map.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/development/plot_life_expectancy_map.py"


rule asr_by_income:
    """Age-standardised rate by population-weighted municipal income group; rate ratios and correlations."""
    input:
        ages="data/municipality_deaths_pop_age.tsv",
        asr="results/asr_municipality.tsv",
        income="data/income_municipality.tsv",
        ufs="data/uf_regions.tsv",
        standard=config["asr"]["standard"],
    output:
        groups="results/asr_by_income_group.tsv",
        summary="results/asr_income_summary.tsv",
        municipality="results/asr_income_municipality.tsv",
    log:
        "logs/asr_by_income.log",
    conda:
        "envs/timeseries.yaml"
    script:
        f"{S}/asr_by_income.py"


rule plot_asr_income:
    """Map of municipal income groups and the rate by income group."""
    input:
        municipality="results/asr_income_municipality.tsv",
        groups="results/asr_by_income_group.tsv",
        summary="results/asr_income_summary.tsv",
        municipalities="cache/ibge_municipalities.geojson",
        states="cache/ibge_states.geojson",
        style=f"{S}/plot_style.py",
        mesh="scripts/geo/mesh.py",
    output:
        map="plots/income_municipality_map.png",
        ratio="plots/asr_by_income.png",
    log:
        "logs/plot_asr_income.log",
    conda:
        "envs/timeseries.yaml"
    script:
        f"{S}/plot_asr_income.py"


rule deaths_by_age:
    """Deaths per year x sex x 5-year age group x site, and age at death per series and year."""
    input:
        db=DATABASE,
    output:
        table="data/deaths_year_sex_age_site.tsv",
        age_at_death="results/age_at_death.tsv",
        excluded="results/deaths_by_age_excluded.tsv",
    log:
        "logs/deaths_by_age.log",
    conda:
        "envs/timeseries.yaml"
    script:
        f"{S}/aggregate_by_age.py"


rule age_specific_rates:
    """Age-specific death rates per year, and their annual percent change (quasi-Poisson regression)."""
    input:
        deaths="data/deaths_year_sex_age_site.tsv",
        population="data/population_uf_sex_age.tsv",
    output:
        rates="results/age_specific_rates.tsv",
        trends="results/age_specific_trends.tsv",
    log:
        "logs/age_specific_rates.log",
    conda:
        "envs/timeseries.yaml"
    script:
        f"{S}/age_specific_rates.py"


rule apc_model:
    """Age-period-cohort models: net and local drifts, period and cohort rate ratios, curvature tests."""
    input:
        deaths="data/deaths_year_sex_age_site.tsv",
        population="data/population_uf_sex_age.tsv",
    output:
        summary="results/apc_summary.tsv",
        local="results/apc_local_drifts.tsv",
        cohort="results/apc_cohort_rr.tsv",
        period="results/apc_period_rr.tsv",
    log:
        "logs/apc_model.log",
    conda:
        "envs/timeseries.yaml"
    script:
        f"{S}/apc_model.py"


rule plot_age:
    """Figures of the age analyses: age at death, pyramid, age-specific rates and trends, APC results."""
    input:
        table="data/deaths_year_sex_age_site.tsv",
        age_at_death="results/age_at_death.tsv",
        by_site="results/deaths_by_year_site.tsv",
        rates="results/age_specific_rates.tsv",
        trends="results/age_specific_trends.tsv",
        local="results/apc_local_drifts.tsv",
        cohort="results/apc_cohort_rr.tsv",
        summary="results/apc_summary.tsv",
        style=f"{S}/plot_style.py",
    output:
        age_at_death="plots/age_at_death.png",
        pyramid="plots/death_pyramid.png",
        rates="plots/age_specific_rates.png",
        trends_all="plots/age_specific_trends_both_sexes.png",
        trends_male="plots/age_specific_trends_men.png",
        trends_female="plots/age_specific_trends_women.png",
        cohort="plots/apc_cohort_rr.png",
        local="plots/apc_local_drifts.png",
    log:
        "logs/plot_age.log",
    conda:
        "envs/timeseries.yaml"
    script:
        f"{S}/plot_age.py"


rule download_climate_normals:
    """INMET climatological normals 1991-2020 (temperature, relative humidity); downloaded once into cache/."""
    output:
        [f"cache/inmet_normals_{v}.xlsx" for v in config["climate"]["normals"]["variables"]],
    log:
        "logs/download_climate_normals.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/climate/download_inmet_normals.py"


rule download_inmet_stations:
    """INMET automatic stations, hourly records, one zip per year (heavy: stored under $DATA)."""
    output:
        [DATA / config["climate"]["stations"]["dataset"] / f"{y}.zip" for y in config["climate"]["stations"]["years"]],
    log:
        "logs/download_inmet_stations.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/climate/download_inmet_stations.py"


rule climate_stations_recent:
    """Recent annual climate per INMET automatic station (mean of the configured years, quality rules)."""
    input:
        zips=[DATA / config["climate"]["stations"]["dataset"] / f"{y}.zip" for y in config["climate"]["stations"]["years"]],
    output:
        "results/climate_stations_recent.tsv",
    log:
        "logs/climate_stations_recent.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/climate/climate_stations_recent.py"


rule climate_by_region:
    """Monthly climate normals per region and Brazil (state means, population-weighted)."""
    input:
        normals=[f"cache/inmet_normals_{v}.xlsx" for v in config["climate"]["normals"]["variables"]],
        ufs="data/uf_regions.tsv",
        population="data/population_uf_sex_age.tsv",
    output:
        region="results/climate_normals_region_month.tsv",
        stations="results/climate_normals_stations.tsv",
    log:
        "logs/climate_by_region.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/climate/climate_by_region.py"


rule climate_by_municipality:
    """Recent climate per municipality: station quality control and IDW to the municipality centroids."""
    input:
        stations="results/climate_stations_recent.tsv",
        coordinates="data/municipality_coordinates.tsv",
        population="data/municipality_deaths_pop_age.tsv",
    output:
        municipality="results/climate_municipality.tsv",
        qc="results/climate_stations_qc.tsv",
        summary="results/climate_municipality_summary.tsv",
    log:
        "logs/climate_by_municipality.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/climate/climate_by_municipality.py"


rule plot_climate_map:
    """2 x 2 municipality maps of the recent climate, diverging scale centred on Brazil's mean."""
    input:
        climate="results/climate_municipality.tsv",
        summary="results/climate_municipality_summary.tsv",
        qc="results/climate_stations_qc.tsv",
        stations="results/climate_stations_recent.tsv",
        municipalities="cache/ibge_municipalities.geojson",
        states="cache/ibge_states.geojson",
        style=f"{S}/plot_style.py",
        mesh="scripts/geo/mesh.py",
    output:
        "plots/climate_map_by_municipality.png",
    log:
        "logs/plot_climate_map.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/climate/plot_climate_map.py"


rule stl_by_region:
    """STL seasonal effect of cancer deaths per day, Brazil and regions."""
    input:
        all_causes=ALL_CAUSES,
        ufs="data/uf_regions.tsv",
    output:
        by_region="results/stl_seasonal_by_region.tsv",
        summary="results/stl_region_summary.tsv",
    log:
        "logs/stl_by_region.log",
    conda:
        "envs/timeseries.yaml"
    script:
        f"{S}/stl_by_region.py"


rule plot_season_climate:
    """Stacked panels: seasonal effect of cancer deaths per day, temperature and humidity, by region."""
    input:
        season="results/stl_seasonal_by_region.tsv",
        summary="results/stl_region_summary.tsv",
        climate="results/climate_normals_region_month.tsv",
        style=f"{S}/plot_style.py",
    output:
        "plots/season_climate_by_region.png",
    log:
        "logs/plot_season_climate.log",
    conda:
        "envs/timeseries.yaml"
    script:
        f"{S}/plot_season_climate.py"


rule immediate_cause:
    """Cancer deaths per month by immediate cause of death (line A), and STL seasonal effect per group."""
    input:
        db=DATABASE,
    output:
        monthly="results/immediate_cause_by_month.tsv",
        seasonal="results/immediate_cause_seasonal.tsv",
        summary="results/immediate_cause_summary.tsv",
    log:
        "logs/immediate_cause.log",
    conda:
        "envs/timeseries.yaml"
    script:
        f"{S}/immediate_cause.py"


rule sex_site_immediate_cause:
    """Cancer deaths by sex, cancer site (top sites + other) and immediate cause group, for the Sankey diagram."""
    input:
        db=DATABASE,
        sites="results/deaths_by_year_site.tsv",
    output:
        table="results/sex_site_immediate_cause.tsv",
        excluded="results/sex_site_immediate_cause_excluded.tsv",
    log:
        "logs/sex_site_immediate_cause.log",
    conda:
        "envs/timeseries.yaml"
    script:
        f"{S}/sex_site_immediate_cause.py"


rule plot_sankey:
    """Sankey diagram: sex -> cancer site -> immediate cause of death."""
    input:
        table="results/sex_site_immediate_cause.tsv",
        style=f"{S}/plot_style.py",
    output:
        "plots/sankey_sex_site_cause.png",
    log:
        "logs/plot_sankey.log",
    conda:
        "envs/timeseries.yaml"
    script:
        f"{S}/plot_sankey.py"


rule plot_immediate_cause:
    """Small multiples: seasonal effect of cancer deaths per day by immediate cause."""
    input:
        seasonal="results/immediate_cause_seasonal.tsv",
        summary="results/immediate_cause_summary.tsv",
        style=f"{S}/plot_style.py",
    output:
        "plots/immediate_cause_seasonal.png",
    log:
        "logs/plot_immediate_cause.log",
    conda:
        "envs/timeseries.yaml"
    script:
        f"{S}/plot_immediate_cause.py"


rule painel_aggregate:
    """Painel-Oncologia .dbc files -> aggregated counts (cases by year, state, sex, age, site; by month;
    first treatment, stage and time to treatment); individual records never leave $DATA."""
    input:
        dbc=PAINEL_FILES,
        ufs="data/uf_regions.tsv",
    output:
        cases="data/painel_cases.tsv",
        month="data/painel_cases_month.tsv",
        treatment="results/painel_first_treatment.tsv",
        delay="results/painel_time_to_treatment.tsv",
        qc="results/painel_qc.tsv",
    params:
        dir=str(PAINEL_DIR),
        tmp=str(DATA / config["painel"]["dataset"]),
    log:
        "logs/painel_aggregate.log",
    conda:
        "envs/dbc.yaml"
    script:
        "scripts/painel/aggregate_painel.py"


rule painel_analysis:
    """SUS case ASR vs death ASR (mortality-to-case ratio), time to first treatment and stage."""
    input:
        cases="data/painel_cases.tsv",
        delay="results/painel_time_to_treatment.tsv",
        treatment="results/painel_first_treatment.tsv",
        population="data/population_uf_sex_age.tsv",
        ufs="data/uf_regions.tsv",
        standard=config["asr"]["standard"],
        asr="results/asr_by_year.tsv",
    output:
        asr="results/painel_asr.tsv",
        delay_summary="results/painel_time_to_treatment_summary.tsv",
        stage="results/painel_stage.tsv",
    log:
        "logs/painel_analysis.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/painel/painel_analysis.py"


rule painel_stl:
    """STL decomposition of SUS malignant cancer cases per day (Painel-Oncologia, analysis period)."""
    input:
        month="data/painel_cases_month.tsv",
        calendar="scripts/painel/working_days.py",
    output:
        components="results/painel_stl_monthly.tsv",
        summary="results/painel_stl_summary.tsv",
    log:
        "logs/painel_stl.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/painel/painel_stl.py"


rule plot_painel:
    """Figures of the Painel-Oncologia analysis."""
    input:
        month="data/painel_cases_month.tsv",
        asr="results/painel_asr.tsv",
        delay="results/painel_time_to_treatment.tsv",
        delay_summary="results/painel_time_to_treatment_summary.tsv",
        stage="results/painel_stage.tsv",
        stl="results/painel_stl_monthly.tsv",
    output:
        month_malignant="plots/painel_cases_by_month_malignant.png",
        stl=[f"plots/painel_stl_decomposition_{a}_{b}.png" for a, b in config["painel"]["stl"]["periods"]],
        month_other="plots/painel_cases_by_month_other.png",
        ratio="plots/painel_mortality_case_ratio.png",
        delay="plots/painel_time_to_treatment.png",
        stage="plots/painel_stage.png",
    log:
        "logs/plot_painel.log",
    conda:
        "envs/timeseries.yaml"
    script:
        "scripts/painel/plot_painel.py"


rule session_info:
    """Python and package versions of the analysis environment."""
    output:
        "reports/sessionInfo.txt",
    log:
        "logs/session_info.log",
    conda:
        "envs/report.yaml"
    script:
        f"{S}/session_info.py"


rule report:
    """Self-contained HTML report (shared scripts/html_report.py) from results/ and plots/."""
    input:
        total="results/deaths_by_year.tsv",
        by_site="results/deaths_by_year_site.tsv",
        population="results/population_by_year.tsv",
        plot_total="plots/deaths_by_year.png",
        plot_by_site="plots/deaths_by_year_site.png",
        monthly="results/deaths_by_month.tsv",
        excluded="results/deaths_by_month_excluded.tsv",
        region="results/cancer_by_region_year.tsv",
        asr="results/asr_by_year.tsv",
        asr_excluded="results/asr_excluded.tsv",
        standard=config["asr"]["standard"],
        plot_asr="plots/asr_vs_crude.png",
        plot_asr_region="plots/asr_by_region.png",
        asr_mun="results/asr_municipality.tsv",
        asr_mun_excluded="results/asr_municipality_excluded.tsv",
        plot_asr_map="plots/asr_municipality_map.png",
        income_table="data/income_municipality.tsv",
        income_groups="results/asr_by_income_group.tsv",
        income_summary="results/asr_income_summary.tsv",
        plot_income_map="plots/income_municipality_map.png",
        plot_asr_income="plots/asr_by_income.png",
        life_summary="results/life_expectancy_summary.tsv",
        life_table="data/life_expectancy_municipality.tsv",
        plot_life_map="plots/life_expectancy_municipality_map.png",
        ufs="data/uf_regions.tsv",
        jp_segments="results/joinpoint_segments.tsv",
        jp_aapc="results/joinpoint_aapc.tsv",
        jp_selection="results/joinpoint_model_selection.tsv",
        jp_sensitivity="results/joinpoint_sensitivity.tsv",
        plot_jp_sensitivity="plots/joinpoint_sensitivity.png",
        plot_jp_trends="plots/joinpoint_trends.png",
        plot_jp_aapc="plots/joinpoint_aapc.png",
        stl="results/stl_monthly.tsv",
        stl_by_month="results/stl_seasonal_by_month.tsv",
        stl_summary="results/stl_summary.tsv",
        stl_ljungbox="results/stl_ljungbox.tsv",
        plot_stl="plots/stl_decomposition.png",
        plot_stl_month="plots/stl_seasonal_by_month.png",
        season_region="results/stl_seasonal_by_region.tsv",
        season_region_summary="results/stl_region_summary.tsv",
        climate="results/climate_normals_region_month.tsv",
        climate_stations="results/climate_normals_stations.tsv",
        plot_season_climate="plots/season_climate_by_region.png",
        climate_mun_summary="results/climate_municipality_summary.tsv",
        climate_mun="results/climate_municipality.tsv",
        climate_qc="results/climate_stations_qc.tsv",
        climate_stations_recent="results/climate_stations_recent.tsv",
        plot_climate_map="plots/climate_map_by_municipality.png",
        ic_summary="results/immediate_cause_summary.tsv",
        plot_immediate_cause="plots/immediate_cause_seasonal.png",
        sankey_table="results/sex_site_immediate_cause.tsv",
        sankey_excluded="results/sex_site_immediate_cause_excluded.tsv",
        plot_sankey="plots/sankey_sex_site_cause.png",
        exposome_variables="results/exposome_variables.tsv",
        exposome_correlation="results/exposome_correlation.tsv",
        exposome_correlation_within="results/exposome_correlation_within_state.tsv",
        exposome_tests="results/exposome_correlation_tests.tsv",
        exposome_matrix="results/exposome_matrix.tsv",
        certificate="data/municipality_certificate_indicators.tsv",
        plot_exposome="plots/exposome_correlation.png",
        plot_exposome_within="plots/exposome_correlation_within_state.png",
        exwas="results/exwas.tsv",
        exwas_moran="results/exwas_moran.tsv",
        exwas_observed="data/municipality_site_observed_expected.tsv",
        exwas_excluded="results/exwas_excluded.tsv",
        plot_exwas="plots/exwas_heatmap.png",
        mixture="results/mixture_qgcomp.tsv",
        mixture_weights="results/mixture_weights.tsv",
        plot_mixture="plots/mixture_qgcomp.png",
        bkmr=[f"results/bkmr_{t}.tsv" for t in BKMR_TABLES],
        pm25="data/municipality_pm25.tsv",
        land_cover="data/municipality_land_cover.tsv",
        plot_air_land="plots/air_land_cover_map.png",
        smr="results/smr_municipality.tsv",
        smr_summary="results/smr_summary.tsv",
        exwas_bym2="results/exwas_bym2.tsv",
        neighbours="data/municipality_neighbours.tsv",
        plot_exwas_bym2=["plots/exwas_bym2_heatmap.png", "plots/exwas_bym2_vs_nb.png"],
        exwas_replication=["results/exwas_region.tsv", "results/exwas_replication.tsv"],
        plot_exwas_replication=["plots/exwas_replication_heatmap.png", "plots/exwas_replication_forest.png"],
        variance_explained="results/variance_explained.tsv",
        site_similarity=["results/exwas_site_similarity.tsv", "results/exwas_site_clusters.tsv",
                         "results/exwas_shared_exposures.tsv"],
        plot_site_similarity="plots/exwas_site_similarity.png",
        database_schema="plots/database_schema.png",
        exwas_nonlinear=["results/exwas_nonlinear.tsv", "results/exwas_nonlinear_curves.tsv"],
        plot_exwas_nonlinear=["plots/exwas_nonlinear_heatmap.png", "plots/exwas_nonlinear_curves.png"],
        exwas_change=["results/exwas_change.tsv", "results/exposome_change.tsv", "results/exwas_change_excluded.tsv"],
        plot_exwas_change=["plots/exwas_change_heatmap.png", "plots/exwas_change_vs_cross.png"],
        plot_variance_explained=["plots/variance_explained.png", "plots/variance_explained_single.png"],
        plot_smr=["plots/smr_municipality_map.png", "plots/smr_municipality_map_eb.png"],
        plot_bkmr=["plots/bkmr_overall_pip.png", "plots/bkmr_single_variable.png", "plots/bkmr_univariate.png"],
        age_table="data/deaths_year_sex_age_site.tsv",
        age_at_death="results/age_at_death.tsv",
        age_excluded="results/deaths_by_age_excluded.tsv",
        population_age="data/population_uf_sex_age.tsv",
        age_rates="results/age_specific_rates.tsv",
        age_trends="results/age_specific_trends.tsv",
        apc_summary="results/apc_summary.tsv",
        apc_local="results/apc_local_drifts.tsv",
        apc_cohort="results/apc_cohort_rr.tsv",
        apc_period="results/apc_period_rr.tsv",
        plot_age_at_death="plots/age_at_death.png",
        plot_pyramid="plots/death_pyramid.png",
        plot_age_rates="plots/age_specific_rates.png",
        plot_age_trends_all="plots/age_specific_trends_both_sexes.png",
        plot_age_trends_male="plots/age_specific_trends_men.png",
        plot_age_trends_female="plots/age_specific_trends_women.png",
        plot_apc_cohort="plots/apc_cohort_rr.png",
        plot_apc_local="plots/apc_local_drifts.png",
        painel_qc="results/painel_qc.tsv",
        painel_month="data/painel_cases_month.tsv",
        painel_asr="results/painel_asr.tsv",
        painel_delay="results/painel_time_to_treatment_summary.tsv",
        painel_stage="results/painel_stage.tsv",
        painel_cases="data/painel_cases.tsv",
        painel_first_treatment="results/painel_first_treatment.tsv",
        painel_time_to_treatment="results/painel_time_to_treatment.tsv",
        plot_painel_month_malignant="plots/painel_cases_by_month_malignant.png",
        plot_painel_month_other="plots/painel_cases_by_month_other.png",
        painel_stl="results/painel_stl_monthly.tsv",
        painel_stl_summary="results/painel_stl_summary.tsv",
        plot_painel_stl=[f"plots/painel_stl_decomposition_{a}_{b}.png" for a, b in config["painel"]["stl"]["periods"]],
        plot_painel_ratio="plots/painel_mortality_case_ratio.png",
        plot_painel_delay="plots/painel_time_to_treatment.png",
        plot_painel_stage="plots/painel_stage.png",
        session="reports/sessionInfo.txt",
        config="config.yaml",
        envs=["envs/report.yaml", "envs/timeseries.yaml", "envs/dbc.yaml"],
        scripts=[f"{S}/report.py", "scripts/html_report.py"],
        code=[f"{S}/plot_deaths_by_year.py",
              f"{S}/plot_asr.py", f"{S}/plot_joinpoint.py",
              f"{S}/plot_stl.py", f"{S}/plot_asr_map.py", f"{S}/plot_asr_income.py",
              f"{S}/plot_age.py", f"{S}/plot_season_climate.py",
              f"{S}/plot_immediate_cause.py", f"{S}/plot_sankey.py", "scripts/painel/plot_painel.py",
              "scripts/climate/plot_climate_map.py", "scripts/development/plot_life_expectancy_map.py",
              "scripts/exposome/plot_exposome.py", "scripts/exposome/plot_exwas.py",
              "scripts/exposome/plot_mixture.py", "scripts/exposome/plot_bkmr.py",
              "scripts/exposome/plot_air_land_map.py",
              "scripts/exposome/plot_smr_map.py",
              "scripts/exposome/plot_exwas_bym2.py"],
    output:
        "reports/report.html",
    log:
        "logs/report.log",
    conda:
        "envs/report.yaml"
    script:
        f"{S}/report.py"
