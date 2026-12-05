"""SUS screening exams of one year by municipality of residence, from DATASUS TabNet (Snakemake script).

Wildcards exam, year; params `exam` (config `screening.exams` entry: procedures, ages). The TabNet form (config
`screening.form`, SIA "Produção Ambulatorial do SUS - por local de residência") is read first to map the procedure
codes, the 5-year age bands inside `ages` and the female sex to the form's positional option values (these change
when the form is updated). Then one POST to `screening.query`: rows = municipality of residence, increment = approved
quantity, files = the 12 processing months of the year, CSV ("prn") output. Checks: every procedure and age band is
found; the sum of the rows equals the "Total" line; up to 3 attempts.

Output $DATA/<dataset>/<exam>_<year>.tsv: mun (6 digits, or the TabNet label when it has no code), exams.
"""
import datetime
import html
import re
import sys
import time
import urllib.parse
import urllib.request

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config["screening"]
exam, year = sm.params.exam, int(sm.wildcards.year)


def fetch(url, data=None):
    req = urllib.request.Request(url, data=data, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=1800) as r:
        return r.read().decode("latin-1")


def options(page, name):
    m = re.search(r'<select[^>]*name="' + re.escape(name) + r'"[^>]*>(.*?)</select>', page, re.I | re.S)
    if not m:
        raise ValueError(f"form field {name} not found")
    return [(v, html.unescape(x).strip()) for v, x in re.findall(r'<option[^>]*value="([^"]*)"[^>]*>([^<]*)', m.group(1), re.I)]


form = fetch(cfg["form"])
procs = {label[:10]: v for v, label in options(form, "SProcedimento")}
missing = [p for p in exam["procedures"] if p not in procs]
if missing:
    raise ValueError(f"procedures {missing} not in the form")
a0, a1 = exam["ages"]
bands = []
for v, label in options(form, "SFaixa_etária"):
    m = re.fullmatch(r"(\d+) a (\d+) anos", label)
    if m and int(m.group(1)) >= a0 and int(m.group(2)) <= a1:
        bands.append((v, label))
if not bands or int(re.match(r"\d+", bands[0][1]).group()) != a0 or not bands[-1][1].split(" a ")[1].startswith(str(a1)):
    raise ValueError(f"age bands {bands} do not cover {a0}-{a1}")
[female] = [v for v, label in options(form, "SSexo") if label == "Feminino"]
files = [cfg["file"].format(yymm=f"{year % 100:02d}{m:02d}") for m in range(1, 13)]
available = {v for v, _ in options(form, "Arquivos")}
if set(files) - available:
    raise ValueError(f"files {sorted(set(files) - available)} not in the form")
fields = [("Linha", "Município"), ("Coluna", "--Não-Ativa--"), ("Incremento", "Qtd.aprovada")]
fields += [("Arquivos", f) for f in files] + [("SProcedimento", procs[p]) for p in exam["procedures"]]
fields += [("SSexo", female)] + [("SFaixa_etária", v) for v, _ in bands] + [("formato", "prn"), ("mostre", "Mostra")]
body = urllib.parse.urlencode(fields, encoding="latin-1").encode()
print(f"{datetime.date.today()}: {exam['procedures']} women {[b for _, b in bands]}, files {files[0]}-{files[-1]}",
      file=sys.stderr)

for attempt in range(1, 4):
    try:
        t0 = time.time()
        page = fetch(cfg["query"], body)
        pre = re.search(r"<PRE>(.*?)</PRE>", page, re.S | re.I)
        if not pre:
            raise IOError("no table in the TabNet answer")
        rows, total = [], None
        for line in pre.group(1).splitlines():
            m = re.fullmatch(r'"([^"]*)";(\d+)', line.strip())
            if not m:
                continue
            label, n = html.unescape(m.group(1)), int(m.group(2))
            if label == "Total":
                total = n
            else:
                code = re.match(r"(\d{6}) ", label)
                rows.append((code.group(1) if code else label, n))
        if total is None or sum(n for _, n in rows) != total:
            raise IOError(f"rows add up to {sum(n for _, n in rows)}, Total line {total}")
        break
    except (OSError, IOError) as e:
        print(f"attempt {attempt} failed: {e}", file=sys.stderr)
        if attempt == 3:
            raise
        time.sleep(60 * attempt)
with open(sm.output[0], "w") as f:
    f.write("mun\texams\n")
    for code, n in rows:
        f.write(f"{code}\t{n}\n")
print(f"{len(rows)} rows, total {total:,} exams, {time.time() - t0:.0f} s", file=sys.stderr)
