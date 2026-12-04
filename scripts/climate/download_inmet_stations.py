"""Download the yearly INMET automatic-station files (Snakemake script).

Config `climate.stations`: url template (`{year}`) and years. Each year is one .zip published by INMET
(Banco de Dados Meteorológicos, "dados históricos": one CSV of hourly records per automatic station, with
the station's coordinates in the header). The files go to $DATA/<dataset>/ (heavy, not versioned); the log
keeps the date, URL and size.
"""
import datetime
import os
import shutil
import sys
import urllib.request
import zipfile

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config["climate"]["stations"]

for year, out in zip(cfg["years"], sm.output):
    url = cfg["url"].format(year=year)
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=300) as resp, open(out, "wb") as fh:
        shutil.copyfileobj(resp, fh, length=1 << 20)
    with zipfile.ZipFile(out) as z:
        n = len([f for f in z.namelist() if f.upper().endswith(".CSV")])
    print(f"{datetime.date.today()} {year}: {url}, {os.path.getsize(out):,} bytes, {n} station files",
          file=sys.stderr)
