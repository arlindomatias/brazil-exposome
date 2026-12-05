"""Weighted principal-component helpers shared by the map PCA and MFA scripts (imported through sys.path).

Row weights w are normalised to sum 1 by the callers. Ranks are weighted mid-percentile ranks; z-scores use weighted
means and SDs; missing values are imputed by weighted iterative PCA (the non-regularised algorithm of
missMDA::imputePCA, method "EM").
"""
import numpy as np


def weighted_rank(x, w):
    """Mid-percentile rank in (0, 1) with weights; NaN stays NaN."""
    out = np.full(len(x), np.nan)
    ok = ~np.isnan(x)
    xv, wv = x[ok], w[ok]
    o = np.argsort(xv, kind="mergesort")
    xs, ws = xv[o], wv[o]
    _, start, counts = np.unique(xs, return_index=True, return_counts=True)
    gw = np.add.reduceat(ws, start)
    mid = (np.cumsum(gw) - gw / 2) / ws.sum()
    r = np.empty(len(xv))
    r[o] = np.repeat(mid, counts)
    out[ok] = r
    return out


def standardise(z, w):
    """Weighted z-scores per column, using the rows with a value."""
    z = z.copy()
    for j in range(z.shape[1]):
        ok = ~np.isnan(z[:, j])
        m = np.average(z[ok, j], weights=w[ok])
        sd = np.sqrt(np.average((z[ok, j] - m) ** 2, weights=w[ok]))
        z[:, j] = (z[:, j] - m) / sd
    return z


def eig(z, w):
    """Eigenvalues (descending) and eigenvectors of the weighted cross-product matrix Z' diag(w) Z."""
    c = (z * w[:, None]).T @ z
    vals, vecs = np.linalg.eigh(c)
    return vals[::-1], vecs[:, ::-1]


def impute(z, w, ncp, max_iter, tol):
    """Iterative PCA imputation (weighted); returns the completed matrix and the number of iterations."""
    miss = np.isnan(z)
    if not miss.any():
        return z, 0
    zc = np.where(miss, 0.0, z)   # 0 = weighted mean of the standardised observed values
    for it in range(1, int(max_iter) + 1):
        mu = w @ zc
        _, vecs = eig(zc - mu, w)
        v = vecs[:, :int(ncp)]
        rec = mu + (zc - mu) @ v @ v.T
        new = np.where(miss, rec, z)
        delta = np.abs(new - zc)[miss].max()
        zc = new
        if delta < float(tol):
            return zc, it
    raise RuntimeError(f"imputation did not converge in {max_iter} iterations (last change {delta:.2e})")


def congruence(a, b):
    """Tucker congruence coefficient of two loading vectors."""
    return float(a @ b / np.sqrt((a @ a) * (b @ b)))


def wcorr(a, b, w):
    """Weighted Pearson correlation over the rows where a is not missing."""
    ok = ~np.isnan(a)
    a, b, wa = a[ok], b[ok], w[ok] / w[ok].sum()
    ca, cb = a - wa @ a, b - wa @ b
    return float((wa @ (ca * cb)) / np.sqrt((wa @ ca ** 2) * (wa @ cb ** 2)))
