"""Download every file of a DATASUS FTP directory that matches a pattern, and write a manifest (Snakemake script).

For sources whose monthly files have gaps (the SIA APAC-medication files miss some state-months), the wanted names
cannot be fixed outputs. params.directory = ftp://host/path; params.pattern = regular expression of the wanted names
(case-insensitive); params.expected = names that should exist (reported when missing, not an error);
params.dest = local folder. Each file is fetched in binary mode into a temporary name, its size compared with the
listing, then renamed; up to 3 attempts. Files already present with the listed size are kept.
Output: the manifest TSV (file, path, size, status = downloaded | kept | missing).
"""
import ftplib
import os
import re
import sys
import time
import urllib.parse

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
url = urllib.parse.urlparse(sm.params.directory)
host, directory = url.hostname, url.path.rstrip("/")
pat = re.compile(sm.params.pattern, re.I)
dest = sm.params.dest
os.makedirs(dest, exist_ok=True)


def connect():
    ftp = ftplib.FTP(host, timeout=300)
    ftp.login()
    ftp.voidcmd("TYPE I")
    ftp.cwd(directory)
    return ftp


ftp = connect()
listing = {}
for line in ftp.nlst():
    name = os.path.basename(line)
    if pat.fullmatch(name):
        listing[name.upper()] = name
rows = []
for key in sorted(listing):
    name = listing[key]
    out = os.path.join(dest, key)
    for attempt in range(3):
        try:
            size = ftp.size(name)
            if os.path.exists(out) and os.path.getsize(out) == size:
                rows.append((key, out, size, "kept"))
                break
            tmp = out + ".part"
            with open(tmp, "wb") as f:
                ftp.retrbinary(f"RETR {name}", f.write, blocksize=1 << 20)
            if os.path.getsize(tmp) != size:
                raise IOError(f"{name}: {os.path.getsize(tmp)} bytes, expected {size}")
            os.replace(tmp, out)
            rows.append((key, out, size, "downloaded"))
            print(f"downloaded {name} ({size:,} bytes)", file=sys.stderr)
            break
        except ftplib.all_errors + (IOError,) as err:
            print(f"{name}: attempt {attempt + 1}: {err}", file=sys.stderr)
            time.sleep(10 * (attempt + 1))
            try:
                ftp.close()
            except Exception:
                pass
            ftp = connect()
    else:
        raise RuntimeError(f"{name}: failed after 3 attempts")
missing = sorted(set(n.upper() for n in sm.params.expected) - set(listing))
rows += [(m, "", 0, "missing") for m in missing]
print(f"{len(listing)} files ({sum(r[2] for r in rows) / 1e9:.2f} GB); missing on the FTP: {missing}", file=sys.stderr)
with open(sm.output[0], "w") as f:
    f.write("file\tpath\tsize\tstatus\n")
    for r in rows:
        f.write("\t".join(map(str, r)) + "\n")
