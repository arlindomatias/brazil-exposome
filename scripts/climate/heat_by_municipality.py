"""Hot days per municipality and year from the BR-DWGD daily maximum temperature (Snakemake script).

Input: the BR-DWGD daily zip (config `climate.daily_file`; NetCDF4 files Tmax_<start>_<end>_...nc, int16 with
scale_factor / add_offset, one chunk per day). The Tmax files that cover the years needed (first year of params
`normal` to params `last_year`) are extracted to a temporary folder next to the zip (removed at the end) and read one
year at a time. The municipal daily Tmax is the area-weighted mean of the 0.1-degree cells (scripts/climate/zonal.py,
same weights as the other climate variables; cells without data on the first day are excluded).

Per municipality (config `climate.heat`):
- threshold of each calendar day = `percentile` of the municipal Tmax over the `normal` years in a `window_days`-day
  window centred on the day (29 February uses 28 February); tx90p_days = days of the year above it (ETCCDI TX90p as
  a count; expected ~36.5 per year over the normal; in-base years are not bootstrapped, a small inhomogeneity);
- hot_days = days with Tmax > `hot_threshold` °C.
Check (logged): mean tx90p_days over the normal period.

Output data/municipality_heat.tsv: mun, year, tx90p_days, hot_days.
"""
import datetime
import os
import re
import shutil
import sys
import tempfile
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
heat = cfg["heat"]
ref0, ref1 = [int(y) for y in sm.params.normal]
y_first, y_last = ref0, int(sm.params.last_year)
codes, shapes, _ = load_mesh(sm.input.municipalities, sm.input.states)
coords = pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str}).set_index("mun")

z = zipfile.ZipFile(sm.input.daily)
members = []
for n in z.namelist():
    m = re.match(r"Tmax_(\d{4})\d{4}_(\d{4})\d{4}_.*\.nc$", n)
    if m and int(m.group(2)) >= y_first and int(m.group(1)) <= y_last:
        members.append((int(m.group(1)), int(m.group(2)), n))
members.sort()
covered = {y for a, b, _ in members for y in range(a, b + 1)}
if set(range(y_first, y_last + 1)) - covered:
    raise ValueError(f"years {sorted(set(range(y_first, y_last + 1)) - covered)} not in the daily zip")

tmp = tempfile.mkdtemp(prefix="tmax_", dir=os.path.dirname(sm.input.daily))
try:
    series, dates, W = [], [], None
    for a, b, name in members:
        path = os.path.join(tmp, name)
        with z.open(name) as src, open(path, "wb") as dst:
            shutil.copyfileobj(src, dst, 64 << 20)
        with h5py.File(path, "r") as f:
            d = f["Tmax"]
            scale, offset = float(d.attrs["scale_factor"][0]), float(d.attrs["add_offset"][0])
            fill = d.attrs["_FillValue"][0]
            t = pd.to_datetime("1961-01-01") + pd.to_timedelta(f["time"][:], unit="h")
            if W is None:
                lat, lon = f["latitude"][:].astype(float), f["longitude"][:].astype(float)
                valid = d[0] != fill
                W = municipality_weights(codes, shapes, lat, lon, valid, int(cfg["subdivide"]), coords)
                flat = np.concatenate([ii * len(lon) + jj for _, ii, jj, _, _ in W])
                wts = np.concatenate([wt for *_, wt, _ in W]).astype(np.float32)
                starts = np.cumsum([0] + [len(wt) for *_, wt, _ in W])[:-1]
                print(f"grid {d.shape}; valid cells {valid.mean():.3f}; {len(flat)} municipality-cell weights",
                      file=sys.stderr)
            for y in range(max(a, y_first), min(b, y_last) + 1):
                k = np.nonzero(t.year == y)[0]
                raw = d[k[0]:k[-1] + 1].reshape(len(k), -1)[:, flat]
                if (raw == fill).any():
                    raise ValueError(f"{y}: missing Tmax in a weighted cell")
                v = (raw.astype(np.float32) * scale + offset) * wts
                series.append(np.add.reduceat(v, starts, axis=1))
                dates.append(t[k])
        os.remove(path)
        print(f"{name}: read {max(a, y_first)}-{min(b, y_last)}", file=sys.stderr)
finally:
    shutil.rmtree(tmp, ignore_errors=True)

T = np.concatenate(series)                                   # days x municipalities
dates = pd.DatetimeIndex(np.concatenate(dates))
md = dates.strftime("%m-%d")
doy = pd.DatetimeIndex(pd.to_datetime("2001-" + np.where(md == "02-29", "02-28", md))).dayofyear.to_numpy() - 1
yr = dates.year.to_numpy()
base = (yr >= ref0) & (yr <= ref1)
half = int(heat["window_days"]) // 2
thr = np.empty((365, T.shape[1]), dtype=np.float32)
for day in range(365):
    near = np.isin(doy, [(day + o) % 365 for o in range(-half, half + 1)]) & base
    thr[day] = np.percentile(T[near], float(heat["percentile"]), axis=0)
above = T > thr[doy]
hot = T > float(heat["hot_threshold"])
rows = []
for y in range(y_first, y_last + 1):
    s = yr == y
    rows.append(pd.DataFrame({"mun": codes, "year": y, "tx90p_days": above[s].sum(axis=0),
                              "hot_days": hot[s].sum(axis=0)}))
out = pd.concat(rows, ignore_index=True)
out.to_csv(sm.output[0], sep="\t", index=False)
b = out[out["year"].between(ref0, ref1)]
print(f"{datetime.date.today()}: tx90p_days over {ref0}-{ref1}: mean {b['tx90p_days'].mean():.1f} (expected "
      f"~{365.25 * (1 - float(heat['percentile']) / 100):.1f})", file=sys.stderr)
print("municipal mean by year:\n" + out.groupby("year")[["tx90p_days", "hot_days"]].mean().round(1).to_string(),
      file=sys.stderr)
