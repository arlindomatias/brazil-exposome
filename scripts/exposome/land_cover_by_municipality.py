"""Land cover shares per municipality from the MapBiomas statistics table (Snakemake script).

Reads the zip downloaded by download_mapbiomas.py (one .xlsx inside, sheet COVERAGE_*: one row per biome x
municipality x land cover class, area in ha per year y1985..). Stdlib xlsx reader (streaming XML; no openpyxl).
Class 0 (not observed) is left out of the mapped area. Rows are summed over biomes (a municipality crossed by two biomes has two rows per class). For each year in config
`land_cover.years` and each group in `land_cover.groups` (lists of MapBiomas Collection 11 class IDs, legend sheet
LEGEND_CODE) the share of the municipality's mapped area is computed. Municipality = first 6 digits of `geocode`.

Output data/municipality_land_cover.tsv: mun, year, variable, value (% of mapped area), area_ha (mapped area).
"""
import io
import re
import sys
import zipfile
import xml.etree.ElementTree as ET
from collections import defaultdict

import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config["land_cover"]
years = [int(y) for y in cfg["years"]]
EXCLUDE = {0}                       # class 0 = not observed (clouds, no data): left out of the mapped area
groups = {k: set(int(c) for c in v["classes"]) for k, v in cfg["groups"].items()}
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
REL = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"

outer = zipfile.ZipFile(sm.input[0])
inner_name = [n for n in outer.namelist() if n.endswith(".xlsx")][0]
z = zipfile.ZipFile(io.BytesIO(outer.read(inner_name)))
wb = ET.fromstring(z.read("xl/workbook.xml"))
sheet = next(s for s in wb.iter(NS + "sheet") if s.get("name").upper().startswith("COVERAGE"))
rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
target = next(r.get("Target") for r in rels if r.get("Id") == sheet.get(REL))
target = "xl/" + target.lstrip("/").removeprefix("xl/")
ss = ["".join(t.itertext()) for t in ET.fromstring(z.read("xl/sharedStrings.xml")).iter(NS + "si")]
print(f"{inner_name}: sheet {sheet.get('name')} -> {target}", file=sys.stderr)


def col_index(ref):
    n = 0
    for ch in re.match(r"[A-Z]+", ref).group(0):
        n = n * 26 + ord(ch) - 64
    return n - 1


area = defaultdict(float)          # (mun, class, year) -> ha
header, nrows = None, 0
for _, el in ET.iterparse(z.open(target)):
    if el.tag != NS + "row":
        continue
    cells = {}
    for c in el.iter(NS + "c"):
        v = c.find(NS + "v")
        if v is not None:
            cells[col_index(c.get("r"))] = ss[int(v.text)] if c.get("t") == "s" else v.text
    el.clear()
    if header is None:
        header = {name: i for i, name in cells.items()}
        ig, ic = header["geocode"], header["class"]
        iy = {y: header[f"y{y}"] for y in years}
        continue
    if ig not in cells or ic not in cells:
        continue
    mun, cls = str(cells[ig]).split(".")[0][:6], int(float(cells[ic]))
    for y, i in iy.items():
        if i in cells:
            area[(mun, cls, y)] += float(cells[i])
    nrows += 1

a = pd.Series(area).rename_axis(["mun", "cls", "year"]).reset_index(name="ha")
known = set().union(*groups.values())
print(f"{nrows:,} rows, {a['mun'].nunique()} municipalities, classes {sorted(a['cls'].unique())}; "
      f"classes in no group: {sorted(set(a['cls']) - known)}", file=sys.stderr)
a = a[~a["cls"].isin(EXCLUDE)]
total = a.groupby(["mun", "year"])["ha"].sum().rename("area_ha")
rows = []
for var, cls in groups.items():
    g = a[a["cls"].isin(cls)].groupby(["mun", "year"])["ha"].sum().reindex(total.index, fill_value=0)
    rows.append(pd.DataFrame({"variable": var, "value": 100 * g / total, "area_ha": total}).reset_index())
out = pd.concat(rows)[["mun", "year", "variable", "value", "area_ha"]].sort_values(["variable", "year", "mun"])
out.to_csv(sm.output[0], sep="\t", index=False, float_format="%.5g")
for (var, y), g in out.groupby(["variable", "year"]):
    w = (g["value"] * g["area_ha"]).sum() / g["area_ha"].sum()
    print(f"{var} {y}: Brazil {w:.2f}%, municipal median {g['value'].median():.2f}%, max {g['value'].max():.1f}%",
          file=sys.stderr)
