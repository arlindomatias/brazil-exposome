"""Helpers for the IBGE GeoJSON meshes, shared by the map scripts (imported through sys.path)."""
import json

import numpy as np


def rings(geom):
    """Outer rings of a GeoJSON Polygon/MultiPolygon (holes are left out: no municipality has an enclave
    that matters at this scale)."""
    polys = [geom["coordinates"]] if geom["type"] == "Polygon" else geom["coordinates"]
    return [np.asarray(p[0]) for p in polys]


def load_mesh(municipalities, states):
    """Municipality codes (6 digits), their rings, and the state outline rings."""
    mun = json.load(open(municipalities))["features"]
    st = json.load(open(states))["features"]
    codes = [f["properties"]["codarea"][:6] for f in mun]
    shapes = [rings(f["geometry"]) for f in mun]
    state_lines = [r for f in st for r in rings(f["geometry"])]
    return codes, shapes, state_lines
