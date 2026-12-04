"""Download the MapBiomas land cover statistics per biome x state x municipality (Snakemake script).

Source (config `land_cover`): MapBiomas Brasil, Collection 11 (30 m Landsat, 1985-2025, CC BY 4.0), table of area
(ha) per land cover class, biome, state and municipality, published as a zip (one .xlsx inside) on Google Drive
from https://brasil.mapbiomas.org/estatisticas/. Drive answers large files with a virus-scan page whose form gives
the real download URL; it is followed here. The zip goes to $DATA/<dataset>/ (heavy, not versioned).
"""
import datetime
import html
import os
import re
import shutil
import sys
import urllib.parse
import urllib.request
import zipfile

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config["land_cover"]
out = sm.output[0]


def get(url):
    return urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"}), timeout=1800)


with get(cfg["url"]) as resp:
    head = resp.read(1 << 16)
    if head.lstrip().startswith(b"<!DOCTYPE html") or b"<html" in head[:200]:
        page = head.decode("utf-8", "replace") + resp.read().decode("utf-8", "replace")
        action = html.unescape(re.search(r'<form[^>]*action="([^"]+)"', page).group(1))
        fields = dict(re.findall(r'<input type="hidden" name="(\w+)" value="([^"]*)"', page))
        url = action + "?" + urllib.parse.urlencode(fields)
        with get(url) as r2, open(out, "wb") as fh:
            shutil.copyfileobj(r2, fh, length=1 << 20)
    else:
        url = cfg["url"]
        with open(out, "wb") as fh:
            fh.write(head)
            shutil.copyfileobj(resp, fh, length=1 << 20)
names = zipfile.ZipFile(out).namelist()
if not any(n.endswith(".xlsx") for n in names):
    raise ValueError(f"no .xlsx inside {out}: {names}")
print(f"{datetime.date.today()}: {url}, {os.path.getsize(out):,} bytes, contents {names}", file=sys.stderr)
