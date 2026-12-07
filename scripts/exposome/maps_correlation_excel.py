"""Excel workbook of the exposome correlation results (Snakemake script).

Input: results/maps_correlation_matrix.tsv (scripts/exposome/maps_correlation_matrix.py) and
results/exposome_dictionary.tsv. Optional input `subset` (results/maps_correlation.tsv, scripts/exposome/
plot_maps_correlation.py): the workbook then holds only those pairs (the variables drawn on the maps), with the
number, short label and map set of each variable as in plots/maps_correlation_<year>.png and the asterisk of the
figure (column `marked`); every statistic comes from the correlation table (nothing is recomputed). Sheets:
- "Notes": what each column means, methods, counts per census year (computed from the table);
- "Variables": the variable dictionary (name, layer, domain, label, unit, years; with a subset also the map set,
  short label and number of the variable in each year's figure);
- "Pairs <year>": one row per pair of variables, sorted by |rho| (largest first), with the effect size, 95% CI,
  naive and spatially corrected p and Benjamini-Hochberg q values; rho coloured on the diverging heatmap palette
  (blue negative, white 0, red positive), spatial q < alpha in bold;
- "Matrix <year>": square matrix of rho (lower and upper triangles filled), in the domain order (full workbook) or
  in the figure order with "n. label" headers (subset: significant pairs in bold, marked pairs shown with "*" by the
  number format, the cell still holds the number).
Values are written as numbers (no formulas: the workbook is a copy of the TSV, which stays the reference table).
Arial throughout; header row frozen, auto-filter on the pair sheets.
"""
import sys

import numpy as np
import pandas as pd
from openpyxl import Workbook
from openpyxl.formatting.rule import ColorScaleRule
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
alpha = float(sm.config["exposome"]["alpha"])
cor = pd.read_csv(sm.input.table, sep="\t", dtype={"year": str})
dic = pd.read_csv(sm.input.dictionary, sep="\t")
subset = pd.read_csv(sm.input.subset, sep="\t", dtype={"year": str}) if hasattr(sm.input, "subset") else None
full_vars = {str(y): len(set(g["var1"]) | set(g["var2"])) for y, g in cor.groupby("year")}
years = [str(v) for v in sm.params.years]   # period labels (config maps.correlation.periods)
PERIOD_NOTE = "; ".join(f"{k} = " + ("mean of the censuses " + " and ".join(map(str, v)) if len(v) > 1 else f"census {v[0]}")
                        for k, v in sm.config["maps"]["correlation"]["periods"].items())
FONT, BOLD = Font(name="Arial", size=10), Font(name="Arial", size=10, bold=True)
HEAD_FILL = PatternFill("solid", fgColor="E6E6E6")
BLUE, WHITE, RED = "1207A3", "FFFEFE", "BB0103"          # plot_style.HEATMAP
wb = Workbook()

COLUMNS = {
    "year": "Period of the exposome values (" + PERIOD_NOTE + ")",
    "var1": "Variable 1 (name as in the exposome dictionary)",
    "var2": "Variable 2",
    "domain1": "Domain of variable 1",
    "domain2": "Domain of variable 2",
    "rho": "Spearman correlation across municipalities (effect size)",
    "ci_low": "Lower limit of the 95% confidence interval of rho (Fisher z, Bonett-Wright SE, effective sample size)",
    "ci_high": "Upper limit of the 95% confidence interval of rho",
    "r2": "rho squared (share of rank variance shared by the two variables)",
    "effect_size": "Cohen's class of |rho|: negligible < 0.1, small 0.1-0.3, moderate 0.3-0.5, large >= 0.5",
    "n": "Municipalities with both values (pairwise complete)",
    "p_naive": "Two-sided p value of the usual t test (assumes independent municipalities: far too small)",
    "q_naive": "Benjamini-Hochberg adjusted p value of p_naive (pairs of the same period)",
    "n_eff": "Effective sample size (Dutilleul) given the spatial autocorrelation of both variables",
    "p_spatial": "Two-sided p value of Dutilleul's modified t test (n_eff - 2 df): MAIN test",
    "q_spatial": "Benjamini-Hochberg adjusted p value of p_spatial (pairs of the same period): MAIN adjusted p",
}

if subset is not None:
    mark_effect = sm.config["maps"]["correlation"]["mark_effect"]
    keys = ["year", "var1", "var2"]
    extra = ["number1", "number2", "label1", "label2", "group1", "group2", "marked"]
    cor = cor.merge(subset[keys + extra], on=keys, how="inner", validate="one_to_one")
    if len(cor) != len(subset):
        raise ValueError("pairs of the subset are missing from the correlation table")
    cols = {}
    for k, v in COLUMNS.items():
        if k in ("domain1", "domain2"):
            continue
        cols[k] = v
        if k == "var2":
            cols.update({
                "number1": "Number of variable 1 in the figure plots/maps_correlation_<year>.png (row 'n. label')",
                "number2": "Number of variable 2 in the figure",
                "label1": "Short label of variable 1 (as in the figure)",
                "label2": "Short label of variable 2",
                "group1": "Map set of variable 1 (bracket in the figure)",
                "group2": "Map set of variable 2"})
        if k == "q_spatial":
            cols["marked"] = (f"TRUE = asterisk in the figure: q_spatial < {alpha:g} and effect_size in "
                              f"{', '.join(mark_effect)}")
    COLUMNS = cols


def style_header(ws, ncol):
    for c in range(1, ncol + 1):
        cell = ws.cell(row=1, column=c)
        cell.font, cell.fill = BOLD, HEAD_FILL
        cell.alignment = Alignment(wrap_text=True, vertical="center")
    ws.freeze_panes = "A2"


# Notes
ws = wb.active
ws.title = "Notes"
if subset is None:
    lines = [
        ("Brazil municipal exposome: correlation between variables", BOLD),
        ("Source tables: results/maps_correlation_matrix.tsv and results/exposome_dictionary.tsv "
         "(github.com/arlindomatias/brazil-exposome).", FONT),
        ("Unit of analysis: municipality (current IBGE division); one analysis per period (" + PERIOD_NOTE + ") with "
         "the variables that have values in it.", FONT)]
else:
    lines = [
        ("Brazil municipal exposome: correlation between the variables drawn on the maps", BOLD),
        ("Source tables: results/maps_correlation.tsv (selected pairs, figure numbers, map sets, asterisks), "
         "results/maps_correlation_matrix.tsv (all statistics) and results/exposome_dictionary.tsv "
         "(github.com/arlindomatias/brazil-exposome). Figures: plots/maps_correlation_<year>.png.", FONT),
        ("Variables: those of the municipal maps (climate, socioeconomic, demography, health care, land use, air, fire "
         "and pesticides; config maps.grids) plus mean altitude. A variable without values in a period is left out "
         "of it (e.g. vaccination in 2022).", FONT),
        ("Unit of analysis: municipality (current IBGE division); one analysis per period (" + PERIOD_NOTE + ").",
         FONT),
        ("The q values are adjusted (Benjamini-Hochberg) over all pairs of the mapped variables of the same period ("
         + ", ".join(f"{y}: {n} variables" for y, n in full_vars.items())
         + "), exactly as in the figures.", FONT)]
lines += [
    ("Main adjusted p value: q_spatial. Municipalities are spatially autocorrelated (neighbours are alike), so the "
     "naive p values treat ~5,570 municipalities as independent and are far too small; Dutilleul's test replaces n "
     "by an effective sample size computed from Moran's correlograms of the two variables.", FONT),
    (f"Significance threshold used in the highlights: q_spatial < {alpha} (bold in the Pairs sheets"
     + (" and Matrix sheets; '*' after rho in the Matrix sheets = column marked, the asterisk of the figures)."
        if subset is not None else ")."), FONT),
    ("", FONT), ("Columns of the Pairs sheets", BOLD)]
lines += [(f"{k}: {v}", FONT) for k, v in COLUMNS.items()]
lines += [("", FONT), ("Counts per period", BOLD)]
for y, g in cor.groupby("year"):
    nv = len(set(g["var1"]) | set(g["var2"]))
    sig = g["q_spatial"] < alpha
    lines.append((f"{y}: {nv} variables, {len(g):,} pairs; median n_eff {g['n_eff'].median():,.0f} of "
                  f"{g['n'].median():,.0f} municipalities; q_naive < {alpha}: {(g['q_naive'] < alpha).sum():,}; "
                  f"q_spatial < {alpha}: {sig.sum():,}, of which large effect "
                  f"{(sig & (g['effect_size'] == 'large')).sum():,}"
                  + (f", marked (*) {int(g['marked'].sum()):,}" if subset is not None else "")
                  + "; effect sizes: "
                  + ", ".join(f"{k} {v:,}" for k, v in g['effect_size'].value_counts().items()), FONT))
for r, (text, font) in enumerate(lines, start=1):
    c = ws.cell(row=r, column=1, value=text)
    c.font = font
    c.alignment = Alignment(wrap_text=True, vertical="top")
ws.column_dimensions["A"].width = 140

# Variables
ws = wb.create_sheet("Variables")
vcols = ["variable", "layer", "domain", "label", "unit", "time_varying", "years"]
widths = [30, 15, 20, 70, 30, 12, 18]
vtab = dic[vcols]
if subset is not None:
    long = pd.concat([cor[["year", "var" + k, "number" + k, "label" + k, "group" + k]]
                      .set_axis(["year", "variable", "number", "short_label", "group"], axis=1) for k in "12"])
    long = long.drop_duplicates(["year", "variable"])
    base_year = long["year"].value_counts().idxmax()          # the year with most variables sets the row order
    order = long[long["year"] == base_year].sort_values("number")["variable"].tolist()
    order += [v for v in long.sort_values(["year", "number"])["variable"] if v not in order]
    numbers = long.pivot(index="variable", columns="year", values="number").reindex(order)
    info = long.drop_duplicates("variable").set_index("variable").reindex(order)
    vtab = dic.set_index("variable").reindex(order).reset_index()[vcols]
    vtab.insert(1, "group", info["group"].values)
    vtab.insert(2, "short_label", info["short_label"].values)
    for y in years:
        col = numbers[y] if y in numbers.columns else pd.Series(np.nan, index=order)
        vtab.insert(3 + years.index(y), f"number_{y}", col.values)
    widths = [30, 22, 28] + [12] * len(years) + widths[1:]
ws.append(list(vtab.columns))
for row in vtab.itertuples(index=False):
    ws.append([None if (isinstance(v, float) and np.isnan(v)) else (v.item() if hasattr(v, "item") else v)
               for v in row])
style_header(ws, len(vtab.columns))
for k, wdt in zip(range(1, len(vtab.columns) + 1), widths):
    ws.column_dimensions[get_column_letter(k)].width = wdt
for row in ws.iter_rows(min_row=2):
    for c in row:
        c.font = FONT
        if isinstance(c.value, float) and str(ws.cell(row=1, column=c.column).value).startswith("number_"):
            c.number_format = "0"

FMT = {"rho": "0.000", "ci_low": "0.000", "ci_high": "0.000", "r2": "0.000", "n": "#,##0", "n_eff": "#,##0.0",
       "p_naive": "0.00E+00", "q_naive": "0.00E+00", "p_spatial": "0.00E+00", "q_spatial": "0.00E+00"}
WIDTH = {"year": 7, "var1": 30, "var2": 30, "domain1": 20, "domain2": 20, "effect_size": 12, "number1": 9,
         "number2": 9, "label1": 28, "label2": 28, "group1": 22, "group2": 22, "marked": 9}
for y in years:
    g = cor[cor["year"] == y].copy()
    g = g.reindex(g["rho"].abs().sort_values(ascending=False).index)
    ws = wb.create_sheet(f"Pairs {y}")
    cols = list(COLUMNS)
    ws.append(cols)
    for row in g[cols].itertuples(index=False):
        ws.append([None if (isinstance(v, float) and np.isnan(v)) else (v.item() if hasattr(v, "item") else v)
                   for v in row])
    style_header(ws, len(cols))
    last = len(g) + 1
    for k, col in enumerate(cols, start=1):
        letter = get_column_letter(k)
        ws.column_dimensions[letter].width = WIDTH.get(col, 11)
        for (c,) in ws.iter_rows(min_row=2, max_row=last, min_col=k, max_col=k):
            c.font = FONT
            if col in FMT:
                c.number_format = FMT[col]
    kq = cols.index("q_spatial") + 1
    for (c,) in ws.iter_rows(min_row=2, max_row=last, min_col=kq, max_col=kq):
        if c.value is not None and c.value < alpha:
            c.font = BOLD
    kr = get_column_letter(cols.index("rho") + 1)
    ws.conditional_formatting.add(f"{kr}2:{kr}{last}", ColorScaleRule(
        start_type="num", start_value=-1, start_color=BLUE, mid_type="num", mid_value=0, mid_color=WHITE,
        end_type="num", end_value=1, end_color=RED))
    ws.auto_filter.ref = f"A1:{get_column_letter(len(cols))}{last}"

    # square matrix: domain order (full workbook) or figure order (subset)
    if subset is None:
        order = list(dict.fromkeys([g.sort_index()["var2"].iloc[0]] + g.sort_index()["var1"].tolist()))
        names = {v: v for v in order}
    else:
        num = dict(zip(g["var1"], g["number1"])) | dict(zip(g["var2"], g["number2"]))
        lab = dict(zip(g["var1"], g["label1"])) | dict(zip(g["var2"], g["label2"]))
        order = sorted(num, key=num.get)
        names = {v: f"{num[v]}. {lab[v]}" for v in order}
    M = pd.DataFrame(np.nan, index=order, columns=order)
    S = pd.DataFrame(False, index=order, columns=order)       # significant (bold)
    K = pd.DataFrame(False, index=order, columns=order)       # marked (asterisk)
    for r in g.itertuples(index=False):
        M.loc[r.var1, r.var2] = M.loc[r.var2, r.var1] = r.rho
        S.loc[r.var1, r.var2] = S.loc[r.var2, r.var1] = r.q_spatial < alpha
        if subset is not None:
            K.loc[r.var1, r.var2] = K.loc[r.var2, r.var1] = bool(r.marked)
    np.fill_diagonal(M.values, 1.0)
    ws = wb.create_sheet(f"Matrix {y}")
    ws.append(["variable"] + [names[v] for v in order])
    for v in order:
        ws.append([names[v]] + [None if np.isnan(x) else float(x) for x in M.loc[v]])
    style_header(ws, len(order) + 1)
    ws.freeze_panes = "B2"
    ws.column_dimensions["A"].width = 34 if subset is not None else 30
    if subset is not None:
        for k in range(2, len(order) + 2):
            ws.column_dimensions[get_column_letter(k)].width = 11
        ws.row_dimensions[1].height = 54
    for i, row in enumerate(ws.iter_rows(min_row=2), start=0):
        for c in row:
            c.font = FONT
            if c.column > 1:
                c.number_format = "0.00"
                if subset is not None and c.column - 2 != i:
                    if S.iat[i, c.column - 2]:
                        c.font = BOLD
                    if K.iat[i, c.column - 2]:
                        c.number_format = '0.00"*"'
    for (c,) in ws.iter_rows(min_row=2, max_row=len(order) + 1, min_col=1, max_col=1):
        c.font = BOLD
    end = f"{get_column_letter(len(order) + 1)}{len(order) + 1}"
    ws.conditional_formatting.add(f"B2:{end}", ColorScaleRule(
        start_type="num", start_value=-1, start_color=BLUE, mid_type="num", mid_value=0, mid_color=WHITE,
        end_type="num", end_value=1, end_color=RED))
    print(f"{y}: {len(g)} pairs, {len(order)} variables", file=sys.stderr)
wb.save(sm.output[0])
