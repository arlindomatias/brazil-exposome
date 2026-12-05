"""Download one file over HTTP(S) (Snakemake script).

Param `url`; output = one file. Written to a temporary name, its size compared with the Content-Length header, then
renamed; up to 3 attempts (connection resets happen). A file already present with that size is kept. Date, URL
and size are logged.
"""
import datetime
import os
import shutil
import sys
import time
import urllib.request

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
url, out = sm.params.url, sm.output[0]
headers = {"User-Agent": "Mozilla/5.0"}


def fetch():
    with urllib.request.urlopen(urllib.request.Request(url, method="HEAD", headers=headers), timeout=120) as r:
        size = int(r.headers["Content-Length"])
    if os.path.exists(out) and os.path.getsize(out) == size:
        print(f"{out}: present ({size:,} bytes)", file=sys.stderr)
        return
    os.makedirs(os.path.dirname(out), exist_ok=True)
    tmp = out + ".part"
    with urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=600) as r, open(tmp, "wb") as f:
        shutil.copyfileobj(r, f, 1 << 20)
    if os.path.getsize(tmp) != size:
        raise IOError(f"{url}: {os.path.getsize(tmp)} bytes, Content-Length {size}")
    os.replace(tmp, out)
    print(f"{datetime.date.today()}: {url}, {size:,} bytes", file=sys.stderr)


for attempt in range(1, 4):
    try:
        fetch()
        break
    except (OSError, IOError) as e:
        print(f"attempt {attempt} failed: {e}", file=sys.stderr)
        if attempt == 3:
            raise
        time.sleep(15 * attempt)
