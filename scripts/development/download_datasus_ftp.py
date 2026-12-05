"""Download files from the DATASUS FTP (Snakemake script).

params.urls and the outputs are parallel lists (ftp://host/path). Each file is fetched in binary mode into a temporary
name, its size compared with the FTP SIZE answer, then renamed; up to 3 attempts per file. Files already present with
the FTP size are kept (a rerun only fetches what is missing).
"""
import ftplib
import os
import sys
import time
import urllib.parse

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")

urls, outputs = list(sm.params.urls), list(sm.output)
if len(urls) != len(outputs):
    raise ValueError("params.urls and output must have the same length")
host = urllib.parse.urlparse(urls[0]).hostname


def connect():
    ftp = ftplib.FTP(host, timeout=120)
    ftp.login()
    ftp.voidcmd("TYPE I")
    return ftp


ftp = connect()
total = 0
for url, out in zip(urls, outputs):
    path = urllib.parse.urlparse(url).path
    for attempt in range(1, 4):
        try:
            size = ftp.size(path)
            if os.path.exists(out) and os.path.getsize(out) == size:
                print(f"{out}: present ({size} bytes)", file=sys.stderr)
                break
            tmp = out + ".part"
            os.makedirs(os.path.dirname(out), exist_ok=True)
            with open(tmp, "wb") as f:
                ftp.retrbinary(f"RETR {path}", f.write)
            got = os.path.getsize(tmp)
            if got != size:
                raise IOError(f"{path}: {got} bytes, FTP size {size}")
            os.replace(tmp, out)
            total += size
            print(f"{out}: {size} bytes", file=sys.stderr)
            break
        except (*ftplib.all_errors, IOError) as e:
            print(f"{path}: attempt {attempt} failed: {e}", file=sys.stderr)
            if attempt == 3:
                raise
            time.sleep(10 * attempt)
            try:
                ftp.close()
            except Exception:
                pass
            ftp = connect()
ftp.quit()
print(f"downloaded {total / 1e6:.1f} MB", file=sys.stderr)
