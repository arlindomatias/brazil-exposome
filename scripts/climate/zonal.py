"""Area weights of a regular lat/lon grid per municipality polygon (shared by the BR-DWGD scripts).

Each cell is split into `sub` x `sub` sub-points; the weight of a cell in a municipality is the number of its
sub-points inside the municipality polygon (outer rings of the IBGE mesh). Cells not marked `valid` (sea, outside
Brazil) are dropped and the weights renormalised. A municipality with no sub-point on a valid cell takes the nearest
valid cell to its centroid (method "nearest_cell").
"""
import numpy as np
from matplotlib.path import Path


def municipality_weights(codes, shapes, lat, lon, valid, sub, coords):
    """List of (code, rows, cols, weights, method), in the order of `codes`; lat and lon increasing cell centres."""
    VI, VJ = np.nonzero(valid)
    dlat, dlon = lat[1] - lat[0], lon[1] - lon[0]
    offs = (np.arange(sub) + 0.5) / sub - 0.5          # sub-point offsets within a cell, in cell units
    out = []
    for code, rs in zip(codes, shapes):
        weights = {}
        for r in rs:
            a = max(0, int(np.floor((r[:, 1].min() - lat[0]) / dlat + 0.5)))
            b = min(len(lat) - 1, int(np.ceil((r[:, 1].max() - lat[0]) / dlat - 0.5)))
            c = max(0, int(np.floor((r[:, 0].min() - lon[0]) / dlon + 0.5)))
            d = min(len(lon) - 1, int(np.ceil((r[:, 0].max() - lon[0]) / dlon - 0.5)))
            if a > b or c > d:
                continue
            ii, jj = np.meshgrid(np.arange(a, b + 1), np.arange(c, d + 1), indexing="ij")
            sy = (lat[ii][..., None, None] + offs[:, None] * dlat)            # cell x sub-point latitudes
            sx = (lon[jj][..., None, None] + offs[None, :] * dlon)
            sy, sx = np.broadcast_arrays(sy, sx)
            inside = Path(r).contains_points(np.column_stack([sx.ravel(), sy.ravel()])).reshape(sy.shape)
            counts = inside.sum(axis=(2, 3))
            for i, j, n in zip(ii[counts > 0], jj[counts > 0], counts[counts > 0]):
                if valid[i, j]:
                    weights[(i, j)] = weights.get((i, j), 0) + int(n)
        if weights:
            idx = np.array(list(weights))
            wt = np.array(list(weights.values()), dtype=float)
            wt /= wt.sum()
            method = "area_weighted"
        else:
            la, lo = coords.loc[code, "lat"], coords.loc[code, "lon"]
            k = np.argmin((lat[VI] - la) ** 2 + ((lon[VJ] - lo) * np.cos(np.radians(la))) ** 2)
            idx, wt = np.array([[VI[k], VJ[k]]]), np.array([1.0])
            method = "nearest_cell"
        out.append((code, idx[:, 0], idx[:, 1], wt, method))
    return out
