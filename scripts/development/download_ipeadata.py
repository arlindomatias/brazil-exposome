"""Download one JSON series from a public API (Snakemake script): Ipeadata OData v4 or IBGE SIDRA agregados.

Params: `url`. The JSON response is saved unchanged (cache/) and the date,
URL and size are logged.
"""
import datetime
import json
import sys
import urllib.request

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
url = sm.params.url
req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0", "Accept": "application/json"})
with urllib.request.urlopen(req, timeout=300) as resp:
    raw = resp.read()
json.loads(raw)  # fails if the service returned an error page instead of JSON
with open(sm.output[0], "wb") as fh:
    fh.write(raw)
print(f"{datetime.date.today()}: {url}, {len(raw):,} bytes", file=sys.stderr)
