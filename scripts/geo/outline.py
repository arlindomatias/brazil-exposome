"""Map outlines shared by the municipal maps (imported through sys.path).

Style (user decisions 2026-12-05): municipalities without visible borders (edges drawn in their own fill colour,
which closes the hairline gaps between neighbouring polygons), state borders in thin white, country outline in thin
black.
"""
import numpy as np
from matplotlib.collections import LineCollection, PolyCollection

STATE_WIDTH = 0.5
COUNTRY_WIDTH = 0.3
SEAM_WIDTH = 0.25


def country_border(state_rings):
    """Segments of the state rings that belong to one state only = the country's outline (shared state borders
    appear twice in the IBGE mesh, with identical vertices)."""
    count, seg = {}, {}
    for r in state_rings:
        pts = [tuple(np.round(x, 6)) for x in r]
        for a, b in zip(pts, pts[1:]):
            if a != b:
                key = frozenset((a, b))
                count[key] = count.get(key, 0) + 1
                seg[key] = (a, b)
    return [seg[k] for k, n in count.items() if n == 1]


def draw(ax, polys, colours, state_rings, border=None):
    """Filled municipalities, white state borders and the black country outline on `ax`; returns the border so
    figures with several panels compute it once."""
    border = country_border(state_rings) if border is None else border
    ax.add_collection(PolyCollection(polys, facecolors=colours, edgecolors=colours, linewidths=SEAM_WIDTH))
    ax.add_collection(PolyCollection(state_rings, facecolors="none", edgecolors="white", linewidths=STATE_WIDTH))
    ax.add_collection(LineCollection(border, colors="black", linewidths=COUNTRY_WIDTH))
    return border
