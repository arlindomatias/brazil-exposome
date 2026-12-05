"""Download annual satellite-derived surface PM2.5 grids (Snakemake script).

Source (config `pm25`): Atmospheric Composition Analysis Group, Washington University in St. Louis, SatPM
V6.GL.03 (van Donkelaar et al. / Shen et al.; CC BY 4.0), annual mean PM2.5 (ug/m3) at 0.01 degree, South America
tile, NetCDF4, public S3 bucket `satpmdata` (no credentials). One ~50 MB file per job (wildcard `year`) into
$DATA/<dataset>/ (heavy, not versioned); the log keeps the date, URL and size.
"""
import datetime
import os
import shutil
import sys
import urllib.request

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config["pm25"]

for year, out in [(int(sm.wildcards.year), sm.output[0])]:
    url = cfg["url"].format(year=year)
    with urllib.request.urlopen(url, timeout=600) as resp, open(out, "wb") as fh:
        shutil.copyfileobj(resp, fh, length=1 << 20)
    with open(out, "rb") as fh:
        if fh.read(8) != b"\x89HDF\r\n\x1a\n":
            raise ValueError(f"{out} is not a NetCDF4/HDF5 file")
    print(f"{datetime.date.today()} {year}: {url}, {os.path.getsize(out):,} bytes", file=sys.stderr)
