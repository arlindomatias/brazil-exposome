"""Download municipal household income per capita (Snakemake script).

Config `income.sources`: one URL per census year (JSON APIs: Ipeadata OData for the Atlas do
Desenvolvimento Humano, IBGE SIDRA v3 for the 2022 census). Each response is saved unchanged in cache/
(one file per year, same order as the sources) and the date, URL and size are logged.
"""
import datetime
import json
import sys
import urllib.request

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sources = sm.config["income"]["sources"]

for year, out in zip(sources, sm.output):
    url = sources[year]["url"]
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0", "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=300) as resp:
        raw = resp.read()
    json.loads(raw)  # fails if the service returned an error page instead of JSON
    with open(out, "wb") as fh:
        fh.write(raw)
    print(f"{datetime.date.today()} {year}: {url}, {len(raw):,} bytes", file=sys.stderr)
