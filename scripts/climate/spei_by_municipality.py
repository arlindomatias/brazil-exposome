"""Standardised Precipitation-Evapotranspiration Index (SPEI) per municipality (Snakemake script).

Inputs: BR-DWGD monthly grids (zip, config `climate`): pr (monthly total, mm) and ETo (mean of the month, mm/day),
January 1961 on. Per municipality, the area-weighted mean of each grid (scripts/climate/zonal.py, same weights as the
other climate variables) gives the monthly climatic water balance D = pr - ETo x days in the month. SPEI at
config `climate.spei.scale` months (Vicente-Serrano et al. 2010): D accumulated over the last `scale` months;
for each calendar month a three-parameter log-logistic distribution is fitted to the accumulations of the reference
period (params `normal`, 1991-2020). As in the R package SPEI (default since 1.7), the log-logistic is Hosking's
generalized logistic fitted by unbiased L-moments, which also allows negative skewness (the original formula of
Vicente-Serrano et al., shape = 1 / L-skewness, fails for left-skewed balances: 1,566 municipalities in January).
Values beyond the fitted bounds get probability 1e-6 or 1 - 1e-6. The probability is converted to a standard normal
value with the Abramowitz-Stegun approximation of the original method. Check (logged): mean and SD of SPEI over the
reference period (expected ~0 and ~1).

Output data/municipality_spei.tsv: mun, year, spei12 (mean of the 12 monthly SPEI values of the year),
severe_drought_months (months with SPEI <= `climate.spei.severe`), for every complete year from normal[0].
"""
import calendar
import io
import sys
import zipfile

import h5py
import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.params.geo)
from mesh import load_mesh  # noqa: E402

sys.path.insert(0, sm.scriptdir)
from zonal import municipality_weights  # noqa: E402

cfg = sm.config["climate"]
scale, severe = int(cfg["spei"]["scale"]), float(cfg["spei"]["severe"])
ref0, ref1 = [int(y) for y in sm.params.normal]
codes, shapes, _ = load_mesh(sm.input.municipalities, sm.input.states)
coords = pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str}).set_index("mun")
z = zipfile.ZipFile(sm.input.grids)
members = {n.split("_")[0]: n for n in z.namelist() if n.endswith(".nc")}
FIRST = 1961


def read(var):
    with h5py.File(io.BytesIO(z.read(members[var])), "r") as f:
        lat, lon = f["latitude"][:].astype(float), f["longitude"][:].astype(float)
        d = f[var]
        raw = d[:]
        g = raw.astype(np.float32) * float(d.attrs["scale_factor"][0]) + float(d.attrs["add_offset"][0])
        g[raw == d.attrs["_FillValue"][0]] = np.nan
    if g.shape[0] % 12:
        raise ValueError(f"{var}: {g.shape[0]} months is not a whole number of years")
    return lat, lon, g


lat, lon, pr = read("pr")
lat2, lon2, eto = read("ETo")
if not (np.allclose(lat, lat2) and np.allclose(lon, lon2) and pr.shape == eto.shape):
    raise ValueError("pr and ETo grids differ")
n_months = pr.shape[0]
last_year = FIRST + n_months // 12 - 1
days = np.array([calendar.monthrange(FIRST + t // 12, t % 12 + 1)[1] for t in range(n_months)], dtype=np.float32)
valid = np.isfinite(pr).all(axis=0) & np.isfinite(eto).all(axis=0)
print(f"grids {pr.shape}, {FIRST}-{last_year}; valid cells {valid.mean():.3f}", file=sys.stderr)

W = municipality_weights(codes, shapes, lat, lon, valid, int(cfg["subdivide"]), coords)
D = np.empty((len(codes), n_months))
for k, (code, ii, jj, wt, method) in enumerate(W):
    D[k] = (pr[:, ii, jj] @ wt) - (eto[:, ii, jj] @ wt) * days
del pr, eto

# accumulation over `scale` months (NaN for the first scale-1 months)
c = np.cumsum(D, axis=1)
A = np.full_like(D, np.nan)
A[:, scale - 1:] = c[:, scale - 1:] - np.concatenate([np.zeros((len(codes), 1)), c[:, :-scale]], axis=1)

C0, C1, C2, D1, D2, D3 = 2.515517, 0.802853, 0.010328, 1.432788, 0.189269, 0.001308
spei = np.full_like(A, np.nan)
for m in range(12):
    cols = np.arange(m, n_months, 12)
    years_m = FIRST + cols // 12
    ref = np.sort(A[:, cols[(years_m >= ref0) & (years_m <= ref1)]], axis=1)
    N = ref.shape[1]
    i = np.arange(N)
    b0 = ref.mean(axis=1)
    b1 = (ref * i / (N - 1)).mean(axis=1)
    b2 = (ref * i * (i - 1) / ((N - 1) * (N - 2))).mean(axis=1)
    l2, l3 = 2 * b1 - b0, 6 * b2 - 6 * b1 + b0
    k = -l3 / l2                                    # generalized logistic shape (Hosking 1997)
    k = np.where(np.abs(k) < 1e-6, 1e-6, k)
    alpha = l2 * np.sin(k * np.pi) / (k * np.pi)
    xi = b0 - alpha * (1 / k - np.pi / np.sin(k * np.pi))
    x = A[:, cols]
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        arg = 1 - k[:, None] * (x - xi[:, None]) / alpha[:, None]
        y = -np.log(arg) / k[:, None]
        cdf = 1 / (1 + np.exp(-y))
    # outside the support: above the upper bound (k > 0) -> 1, below the lower bound (k < 0) -> 0
    cdf = np.where(arg <= 0, np.where(k[:, None] > 0, 1.0, 0.0), cdf)
    p = np.clip(1 - cdf, 1e-6, 1 - 1e-6)
    sign = np.where(p <= 0.5, 1.0, -1.0)
    p = np.where(p <= 0.5, p, 1 - p)
    w = np.sqrt(-2 * np.log(p))
    spei[:, cols] = sign * (w - (C0 + C1 * w + C2 * w ** 2) / (1 + D1 * w + D2 * w ** 2 + D3 * w ** 3))
    spei[:, cols] = np.where(np.isnan(x), np.nan, spei[:, cols])

yr = FIRST + np.arange(n_months) // 12
refmask = (yr >= ref0) & (yr <= ref1)
print(f"SPEI-{scale} over {ref0}-{ref1}: mean {np.nanmean(spei[:, refmask]):.3f}, SD {np.nanstd(spei[:, refmask]):.3f}; "
      f"share <= {severe}: {np.mean(spei[:, refmask] <= severe):.3f} (normal 0.067)", file=sys.stderr)
rows = []
for y in range(ref0, last_year + 1):
    s = spei[:, yr == y]
    rows.append(pd.DataFrame({"mun": codes, "year": y, f"spei{scale}": s.mean(axis=1),
                              "severe_drought_months": (s <= severe).sum(axis=1)}))
out = pd.concat(rows, ignore_index=True)
out.to_csv(sm.output[0], sep="\t", index=False, float_format="%.4f")
b = out.groupby("year")[["severe_drought_months"]].mean().round(2)["severe_drought_months"].to_dict()
print(f"mean severe-drought months per municipality by year: {b}", file=sys.stderr)
