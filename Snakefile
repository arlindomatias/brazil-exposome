# Brazil exposome atlas: outcome-agnostic municipal exposome layers, one table per layer keyed on the 6-digit IBGE
# municipality code (root workflow, started 2026-12-05). Scripts live in scripts/<role>/ (shared with cancer/).

import os
from pathlib import Path

configfile: "config.yaml"

DATA = Path(os.environ["DATA"])
YEARS = [int(y) for y in config["years"]]


rule all:
    input:
        "data/municipality_coordinates.tsv",
        "data/municipality_neighbours.tsv",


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
