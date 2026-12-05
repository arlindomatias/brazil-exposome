"""Excel workbook of the exposome correlation results (Snakemake script).

Input: results/exposome_correlation_matrix.tsv (scripts/exposome/exposome_correlation_matrix.py) and
results/exposome_dictionary.tsv. Sheets:
- "Notes": what each column means, methods, counts per census year (computed from the table);
- "Variables": the variable dictionary (name, layer, domain, label, unit, years);
- "Pairs <year>": one row per pair of variables, sorted by |rho| (largest first), with the effect size, 95% CI,
  naive and spatially corrected p and Benjamini-Hochberg q values; rho coloured on the diverging heatmap palette
  (blue negative, white 0, red positive), spatial q < alpha in bold;
- "Matrix <year>": square matrix of rho in the figure order (lower and upper triangles filled).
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
cor = pd.read_csv(sm.input.table, sep="\t")
dic = pd.read_csv(sm.input.dictionary, sep="\t")
FONT, BOLD = Font(name="Arial", size=10), Font(name="Arial", size=10, bold=True)
HEAD_FILL = PatternFill("solid", fgColor="E6E6E6")
BLUE, WHITE, RED = "1207A3", "FFFEFE", "BB0103"          # plot_style.HEATMAP
wb = Workbook()

COLUMNS = {
    "year": "Census year of the exposome values",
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
    "q_naive": "Benjamini-Hochberg adjusted p value of p_naive (pairs of the same census year)",
    "n_eff": "Effective sample size (Dutilleul) given the spatial autocorrelation of both variables",
    "p_spatial": "Two-sided p value of Dutilleul's modified t test (n_eff - 2 df): MAIN test",
    "q_spatial": "Benjamini-Hochberg adjusted p value of p_spatial (pairs of the same census year): MAIN adjusted p",
}


def style_header(ws, ncol):
    for c in range(1, ncol + 1):
        cell = ws.cell(row=1, column=c)
        cell.font, cell.fill = BOLD, HEAD_FILL
        cell.alignment = Alignment(wrap_text=True, vertical="center")
    ws.freeze_panes = "A2"


# Notes
ws = wb.active
ws.title = "Notes"
lines = [
    ("Brazil municipal exposome: correlation between variables", BOLD),
    ("Source tables: results/exposome_correlation_matrix.tsv and results/exposome_dictionary.tsv "
     "(github.com/arlindomatias/brazil-exposome).", FONT),
    ("Unit of analysis: municipality (current IBGE division); one analysis per census year (2000, 2010, 2022) with the "
     "variables that have values in that year.", FONT),
    ("Main adjusted p value: q_spatial. Municipalities are spatially autocorrelated (neighbours are alike), so the "
     "naive p values treat ~5,570 municipalities as independent and are far too small; Dutilleul's test replaces n "
     "by an effective sample size computed from Moran's correlograms of the two variables.", FONT),
    (f"Significance threshold used in the highlights: q_spatial < {alpha} (bold in the Pairs sheets).", FONT),
    ("", FONT), ("Columns of the Pairs sheets", BOLD)]
lines += [(f"{k}: {v}", FONT) for k, v in COLUMNS.items()]
lines += [("", FONT), ("Counts per census year", BOLD)]
for y, g in cor.groupby("year"):
    nv = len(set(g["var1"]) | set(g["var2"]))
    lines.append((f"{y}: {nv} variables, {len(g):,} pairs; median n_eff {g['n_eff'].median():,.0f} of "
                  f"{g['n'].median():,.0f} municipalities; q_naive < {alpha}: {(g['q_naive'] < alpha).sum():,}; "
                  f"q_spatial < {alpha}: {(g['q_spatial'] < alpha).sum():,}, of which large effect "
                  f"{((g['q_spatial'] < alpha) & (g['effect_size'] == 'large')).sum():,}; effect sizes: "
                  + ", ".join(f"{k} {v:,}" for k, v in g['effect_size'].value_counts().items()), FONT))
for r, (text, font) in enumerate(lines, start=1):
    c = ws.cell(row=r, column=1, value=text)
    c.font = font
    c.alignment = Alignment(wrap_text=True, vertical="top")
ws.column_dimensions["A"].width = 140

# Variables
ws = wb.create_sheet("Variables")
vcols = ["variable", "layer", "domain", "label", "unit", "time_varying", "years"]
ws.append(vcols)
for row in dic[vcols].itertuples(index=False):
    ws.append(list(row))
style_header(ws, len(vcols))
for k, wdt in zip(range(1, len(vcols) + 1), [30, 15, 20, 70, 30, 12, 18]):
    ws.column_dimensions[get_column_letter(k)].width = wdt
for row in ws.iter_rows(min_row=2):
    for c in row:
        c.font = FONT

FMT = {"rho": "0.000", "ci_low": "0.000", "ci_high": "0.000", "r2": "0.000", "n": "#,##0", "n_eff": "#,##0.0",
       "p_naive": "0.00E+00", "q_naive": "0.00E+00", "p_spatial": "0.00E+00", "q_spatial": "0.00E+00"}
WIDTH = {"year": 7, "var1": 30, "var2": 30, "domain1": 20, "domain2": 20, "effect_size": 12}
for y in [int(v) for v in sm.params.years]:
    g = cor[cor["year"] == y].copy()
    g = g.reindex(g["rho"].abs().sort_values(ascending=False).index)
    ws = wb.create_sheet(f"Pairs {y}")
    cols = list(COLUMNS)
    ws.append(cols)
    for row in g[cols].itertuples(index=False):
        ws.append([None if (isinstance(v, float) and np.isnan(v)) else v for v in row])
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

    # square matrix in the figure order
    order = list(dict.fromkeys([g.sort_index()["var2"].iloc[0]] + g.sort_index()["var1"].tolist()))
    M = pd.DataFrame(np.nan, index=order, columns=order)
    for v1, v2, r in g[["var1", "var2", "rho"]].itertuples(index=False):
        M.loc[v1, v2] = M.loc[v2, v1] = r
    np.fill_diagonal(M.values, 1.0)
    ws = wb.create_sheet(f"Matrix {y}")
    ws.append(["variable"] + order)
    for v in order:
        ws.append([v] + [None if np.isnan(x) else float(x) for x in M.loc[v]])
    style_header(ws, len(order) + 1)
    ws.freeze_panes = "B2"
    ws.column_dimensions["A"].width = 30
    for row in ws.iter_rows(min_row=2):
        for c in row:
            c.font = FONT
            if c.column > 1:
                c.number_format = "0.00"
    for (c,) in ws.iter_rows(min_row=2, max_row=len(order) + 1, min_col=1, max_col=1):
        c.font = BOLD
    end = f"{get_column_letter(len(order) + 1)}{len(order) + 1}"
    ws.conditional_formatting.add(f"B2:{end}", ColorScaleRule(
        start_type="num", start_value=-1, start_color=BLUE, mid_type="num", mid_value=0, mid_color=WHITE,
        end_type="num", end_value=1, end_color=RED))
    print(f"{y}: {len(g)} pairs, {len(order)} variables", file=sys.stderr)
wb.save(sm.output[0])
