"""Download one file shared on Google Drive (Snakemake script).

Params: `url` (https://drive.google.com/uc?id=<id>&export=download) and `expect` (an extension, e.g. ".xlsx",
that must be among the members of the downloaded zip). Drive answers large files with a virus-scan page whose
form gives the real download URL; it is followed here. Used for the MapBiomas statistics zip and the BR-DWGD
monthly grids zip; the file goes to $DATA/<dataset>/ (heavy, not versioned). The log keeps the date, URL, size and
the zip members.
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
out = sm.output[0]


def get(url):
    return urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"}), timeout=1800)


with get(sm.params.url) as resp:
    head = resp.read(1 << 16)
    if head.lstrip().startswith(b"<!DOCTYPE html") or b"<html" in head[:200]:
        page = head.decode("utf-8", "replace") + resp.read().decode("utf-8", "replace")
        action = html.unescape(re.search(r'<form[^>]*action="([^"]+)"', page).group(1))
        fields = dict(re.findall(r'<input type="hidden" name="(\w+)" value="([^"]*)"', page))
        url = action + "?" + urllib.parse.urlencode(fields)
        with get(url) as r2, open(out, "wb") as fh:
            shutil.copyfileobj(r2, fh, length=1 << 20)
    else:
        url = sm.params.url
        with open(out, "wb") as fh:
            fh.write(head)
            shutil.copyfileobj(resp, fh, length=1 << 20)
names = zipfile.ZipFile(out).namelist()
if not any(n.endswith(sm.params.expect) for n in names):
    raise ValueError(f"no {sm.params.expect} inside {out}: {names}")
print(f"{datetime.date.today()}: {url}, {os.path.getsize(out):,} bytes, contents {names}", file=sys.stderr)
