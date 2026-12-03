"""Download INMET climatological normals (Snakemake script).

Config `climate.normals`: url template and the file code of each variable. Writes one .xlsx per variable
(as published by INMET, Normais Climatológicas do Brasil 1991-2020) and logs the date, URL and size.
"""
import datetime
import sys
import urllib.request

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config["climate"]["normals"]

for var, out in zip(cfg["variables"], sm.output):
    url = cfg["url"].format(code=cfg["variables"][var]["code"])
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=120) as resp:
        raw = resp.read()
    if raw[:2] != b"PK":
        raise ValueError(f"{url} did not return an .xlsx file")
    with open(out, "wb") as fh:
        fh.write(raw)
    print(f"{datetime.date.today()} {var}: {url}, {len(raw):,} bytes", file=sys.stderr)
