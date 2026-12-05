"""Excel workbook with the data drawn on the municipal maps (Snakemake script).

Columns come from the map configuration, so a new map grid is added to the workbook without editing this script:
every column of config `maps.grids.<grid>.variables` (a variable, or the share columns of a `predominant` column plus
the predominant category itself) and the altitude of plots/altitude_municipality_map.png. Sheets:
- "Notes": what the workbook holds, how each map uses the columns, and a legend of every column;
- "Variables": label, source and note of each variable in each census year (from the layer dictionaries);
- "Census <year>": one row per municipality (5,570, current IBGE division) with the values of that census year
  (climate = mean of the window around it, see "Variables"), the POPSVS population used to weight Brazil's means;
- "Time-invariant": official IBGE area (weights of the per-km² means) and mean altitude.
Values are copied unchanged from the repository tables (results/layer_*.tsv, data/municipality_elevation.tsv,
data/municipality_area.tsv, data/municipality_names.tsv, data/population_municipality_sex_age.tsv.gz); empty
cell = no value. Each row starts with the code, name, state (UF) and region. No formulas. Arial throughout; header
row and code column frozen, auto-filter on every data sheet.
"""
import os
import sys

import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

sm = snakemake  # noqa: F821
sys.path.insert(0, sm.scriptdir)
import grid_classes  # noqa: E402

sys.stderr = open(sm.log[0], "w")
grids = sm.config["maps"]["grids"]
years = sorted({int(y) for g in grids.values() for y in g["years"]})
FONT, BOLD = Font(name="Arial", size=10), Font(name="Arial", size=10, bold=True)
TITLE = Font(name="Arial", size=13, bold=True)
HEAD_FILL = PatternFill("solid", fgColor="E6E6E6")

layers = {os.path.basename(f)[len("layer_"):-len(".tsv")]: pd.read_csv(f, sep="\t", dtype={"mun": str})
          for f in sm.input.layers}
meta = pd.concat([pd.read_csv(f, sep="\t").assign(layer=os.path.basename(f)[len("layer_"):-len("_variables.tsv")])
                  for f in sm.input.dictionaries])
labels = meta.drop_duplicates("variable").set_index("variable")["label"]
area = pd.read_csv(sm.input.area, sep="\t", dtype={"mun": str}).set_index("mun")
muns = pd.Index(area.index.sort_values(), name="mun")
elev = pd.read_csv(sm.input.elevation, sep="\t", dtype={"mun": str}).set_index("mun")
pop = pd.read_csv(sm.input.population, sep="\t", dtype={"mun": str}, usecols=["mun", "year", "population"])
pop = pop[pop["year"].isin(years)].groupby(["year", "mun"])["population"].sum()

ids = pd.read_csv(sm.input.names, sep="\t", dtype={"mun": str}).set_index("mun").reindex(muns)
if ids.isna().any().any():
    raise ValueError("municipalities without name, state or region")
ids = ids[["municipality", "uf", "state", "region"]]

# columns in map order: (grid, layer, variable or derived column, kind)
cols, legend, classes = [], {}, {}
for gname, g in grids.items():
    for c in g["variables"]:
        c = c if isinstance(c, dict) else {"variable": c}
        lay = c.get("layer", g["layer"])
        if "predominant" in c:
            for v in c["predominant"]:
                cols.append((gname, lay, v, "share"))
            name = "predominant_" + os.path.commonprefix(c["predominant"]).rstrip("_")
            cols.append((gname, lay, name, "predominant"))
            names = c.get("labels", {})
            legend[name] = (f"{c.get('label', 'Predominant category')}: the column among "
                            f"{', '.join(c['predominant'])} with the largest share (ties: the first in that list); "
                            f"labels {', '.join(names.get(v, v) for v in c['predominant'])}")
        else:
            cols.append((gname, lay, c["variable"], "value"))
            if "quantiles" in c:   # class drawn on the map, next to the original value
                zc, zl = bool(c.get("zero_class")), c.get("zero_label", "0")
                t = layers[lay]
                cuts = grid_classes.cut_points([t.loc[t["year"] == int(y), c["variable"]] for y in g["years"]],
                                               int(c["quantiles"]), zc)
                name = c["variable"] + "_class"
                classes[name] = (lay, c["variable"], cuts, zc, zl, [int(y) for y in g["years"]])
                cols.append((gname, lay, name, "class"))
                legend[name] = (f"Class of {c['variable']} drawn on {gname} map: {c['quantiles']} quantiles of the "
                                + ("positive " if zc else "") + "values of census years "
                                + ", ".join(str(y) for y in g["years"]) + " pooled"
                                + (f", plus '{zl}'" if zc else "") + "; classes (lower, upper]: "
                                + "; ".join(grid_classes.labels(cuts, zc, zl)))
            extra = []
            if c.get("scale") == "log":
                extra.append("drawn on a log scale")
            if c.get("weight") == "area":
                extra.append("Brazil's mean weighted by the official area")
            legend[c["variable"]] = labels[c["variable"]] + (f" ({'; '.join(extra)})" if extra else "")
seen, unique = set(), []
for col in cols:
    if col[2] not in seen:
        seen.add(col[2])
        unique.append(col)
cols = unique
for _, _, v, kind in cols:
    if kind == "share":
        legend.setdefault(v, labels[v])


def census_sheet(y):
    out = ids.copy()
    out["population"] = pop.loc[y].reindex(muns)
    for gname, lay, v, kind in cols:
        t = layers[lay]
        t = t[t["year"] == y].set_index("mun").reindex(muns)
        if kind == "class":
            lay2, var, cuts, zc, zl, gyears = classes[v]
            out[v] = grid_classes.classify(t[var], cuts, zc, zl) if y in gyears else pd.NA
        elif kind == "predominant":
            shares = t[[c for g2, l2, c, k in cols if g2 == gname and l2 == lay and k == "share"]]
            complete = shares.notna().all(axis=1)
            names = next((c.get("labels", {}) for c in grids[gname]["variables"]
                          if isinstance(c, dict) and "predominant" in c), {})
            pred = pd.Series(pd.NA, index=muns, dtype=object)
            pred[complete] = shares[complete].idxmax(axis=1).map(lambda k: names.get(k, k))
            out[v] = pred
        else:
            out[v] = t[v]
    return out.reset_index()


sheets = {f"Census {y}": census_sheet(y) for y in years}
inv = ids.copy()
inv["area_km2"] = area["area_km2"].reindex(muns)
inv["altitude_mean"] = elev["altitude_mean"].reindex(muns)
sheets["Time-invariant"] = inv.reset_index()

wb = Workbook()
ws = wb.active
ws.title = "Notes"
lines = [
    ("Data drawn on the municipal maps of the Brazil exposome atlas", TITLE),
    ("", FONT),
    ("One row per municipality (5,570, current IBGE division; mun = 6-digit IBGE code). Values copied unchanged from "
     "the repository tables; empty cell = no value (grey on the maps).", FONT),
    ("Sheets 'Census <year>': values of that census year; climate variables are the mean of the complete years within "
     f"±{sm.config['climate']['window']} years of the census year (window given in 'Variables'). 'population' = POPSVS "
     "population of the census year, the weight of Brazil's means on the maps.", FONT),
    ("Sheet 'Time-invariant': official IBGE area (weight of the per-km² means) and mean altitude (altitude map).", FONT),
    ("Sheet 'Variables': label, source and note of each variable in each census year (definitions change between "
     "years for some variables: read the notes).", FONT),
    ("", FONT),
    ("Maps", BOLD),
]
for gname, g in grids.items():
    names = [c if isinstance(c, str) else (c.get("variable") or c.get("label")) for c in g["variables"]]
    lines.append((f"plots/{gname}_municipality_map.png: {', '.join(names)} (census years "
                  f"{', '.join(str(y) for y in g['years'])})", FONT))
lines.append(("plots/altitude_municipality_map.png: altitude_mean (sheet 'Time-invariant')", FONT))
lines += [("", FONT), ("Columns", BOLD)]
base = {"mun": "IBGE municipality code (6 digits)", "municipality": "Municipality name (IBGE localities API)",
        "uf": "State abbreviation (UF)", "state": "State",
        "region": "Region", "population": "POPSVS resident population of the census year (DATASUS / IBGE estimates)",
        "area_km2": "Official territorial area, km² (IBGE mesh metadata)",
        "altitude_mean": "Mean altitude of the municipality, m (WorldClim 2.1 30 arc-second cells inside it)"}
for k, v in list(base.items()) + list(legend.items()):
    lines.append((f"{k}: {v}", FONT))
for i, (text, font) in enumerate(lines, start=1):
    cell = ws.cell(row=i, column=1, value=text)
    cell.font = font
    cell.alignment = Alignment(wrap_text=True, vertical="top")
ws.column_dimensions["A"].width = 150

ws = wb.create_sheet("Variables")
vtab = meta[meta["variable"].isin([v for _, _, v, k in cols if k in ("value", "share")])]
vtab = vtab[vtab["year"].isin(years)][["variable", "layer", "domain", "label", "year", "source", "note"]]
order = {v: i for i, (_, _, v, _) in enumerate(cols)}
vtab = vtab.sort_values(["variable", "year"], key=lambda s: s.map(order) if s.name == "variable" else s)


def write(ws, df):
    ws.append(list(df.columns))
    for cell in ws[1]:
        cell.font, cell.fill = BOLD, HEAD_FILL
        cell.alignment = Alignment(wrap_text=True, vertical="top")
    for row in df.itertuples(index=False):
        ws.append([None if pd.isna(x) else (x.item() if hasattr(x, "item") else x) for x in row])
    for row in ws.iter_rows(min_row=2):
        for cell in row:
            cell.font = FONT
    for j, col in enumerate(df.columns, start=1):
        width = max(len(str(col)), *(len(str(x)) for x in df[col].head(200))) if len(df) else len(str(col))
        ws.column_dimensions[get_column_letter(j)].width = min(max(width + 2, 8), 60)
    ws.freeze_panes = "B2"
    ws.auto_filter.ref = ws.dimensions


write(ws, vtab)
for name, df in sheets.items():
    write(wb.create_sheet(name), df)
wb.save(sm.output[0])
for name, df in sheets.items():
    print(f"{name}: {len(df)} rows, {df.shape[1]} columns, empty cells per column "
          f"{df.isna().sum()[df.isna().sum() > 0].to_dict()}", file=sys.stderr)
