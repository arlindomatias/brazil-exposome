"""Download files from one DATASUS FTP directory whose file names differ in case (Snakemake script).

params.directory = ftp://host/path of the directory; params.names = wanted file names, parallel to the outputs. The
directory is listed once and each wanted name is matched case-insensitively (SINASC mixes DNAC2005.DBC and
DNAC2005.dbc in the same folder). Each file is fetched in binary mode into a temporary name, its size compared with
the FTP SIZE answer, then renamed; up to 3 attempts per file. Files already present with the FTP size are kept.
A wanted name missing from the listing is an error.
"""
import ftplib
import os
import sys
import time
import urllib.parse

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")

names, outputs = list(sm.params.names), list(sm.output)
if len(names) != len(outputs):
    raise ValueError("params.names and output must have the same length")
url = urllib.parse.urlparse(sm.params.directory)
host, directory = url.hostname, url.path.rstrip("/")


def connect():
    ftp = ftplib.FTP(host, timeout=180)
    ftp.login()
    ftp.voidcmd("TYPE I")
    return ftp


ftp = connect()
listing = {os.path.basename(p).upper(): os.path.basename(p) for p in ftp.nlst(directory)}
missing = [n for n in names if n.upper() not in listing]
if missing:
    raise FileNotFoundError(f"{directory}: not on the FTP: {missing}")
total = 0
for name, out in zip(names, outputs):
    path = f"{directory}/{listing[name.upper()]}"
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
            time.sleep(15 * attempt)
            try:
                ftp.close()
            except Exception:
                pass
            ftp = connect()
ftp.quit()
print(f"downloaded {total / 1e6:.1f} MB", file=sys.stderr)
