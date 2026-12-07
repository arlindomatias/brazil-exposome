"""HTML report of the Brazil exposome atlas (Snakemake script).

Reads the tables in results/ (and two small tables in data/) and the figures in plots/, and writes
reports/report.html with the shared scripts/html_report.py. Every number in the text is computed from the tables.

The figures are 300 dpi PNGs of up to 6,450 px (54 MB in all): the report embeds copies reduced to `max_width`
pixels and a 256-colour palette (params `max_width`), so the HTML stays small enough for GitHub Pages; the PNGs in
plots/ are not changed.
"""
import os
import sys
import tempfile

import numpy as np
import pandas as pd
from PIL import Image

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, os.path.join(sm.scriptdir, ".."))  # repository-level scripts/
from html_report import Report  # noqa: E402

cfg = sm.config
inp = sm.input
YEARS = [int(y) for y in cfg["years"]]
NEURO = "neurodegenerative_diseases"


# ---------------------------------------------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------------------------------------------
def tsv(path, **kw):
    return pd.read_csv(path, sep="\t", **kw)


def num(x, sig=3):
    """Number with `sig` significant digits (no exponent), thousands separators for large values."""
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return "–"
    x = float(x)
    if x == 0:
        return "0"
    if abs(x) >= 10 ** (sig - 1):
        return f"{x:,.0f}"
    digits = max(sig - 1 - int(np.floor(np.log10(abs(x)))), 0)
    return f"{x:,.{digits}f}"


def arrow(values):
    return " → ".join(num(v) for v in values)


tmpdir = tempfile.TemporaryDirectory()
MAX_W = int(sm.params.max_width)


def small(path):
    """Copy of a figure reduced to MAX_W pixels wide and a 256-colour palette, same file name (so the code block
    named after the file is found)."""
    out = os.path.join(tmpdir.name, os.path.basename(path))   # figure file names are unique across plots/
    im = Image.open(path).convert("RGB")
    w, h = im.size
    if w > MAX_W:
        im = im.resize((MAX_W, round(h * MAX_W / w)), Image.LANCZOS)
    im.quantize(256, method=Image.Quantize.MEDIANCUT).save(out, optimize=True)
    return out


def figure(path, caption, code="auto"):
    r.figure(small(path), caption, code=code)


# ---------------------------------------------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------------------------------------------
dictionary = tsv(inp.dictionary)
dict_years = tsv(inp.dictionary_years)
n_values = sum(1 for _ in open(inp.long, encoding="utf-8")) - 1
regions = tsv(inp.regions, dtype={"uf": str})
names = tsv(inp.names, dtype={"mun": str})
pyramids = tsv(inp.pyramids)
corr = tsv(inp.maps_correlation, dtype={"year": str})
corr_full = tsv(inp.maps_correlation_matrix, dtype={"year": str})
mfa_eig = tsv(inp.mfa_eigenvalues)
mfa_groups = tsv(inp.mfa_groups)
mfa_load = tsv(inp.mfa_loadings)
mfa_rv = tsv(inp.mfa_rv)
pest = tsv(inp.pesticide_sources)
grids = cfg["maps"]["grids"]
short = cfg["maps"]["correlation"]["short_labels"]
outcomes = cfg["outcomes"]


def stat(variable, year, column="median"):
    row = dict_years[(dict_years["variable"] == variable) & (dict_years["year"] == year)]
    return float(row[column].iloc[0]) if len(row) else np.nan


def label(variable):
    return short.get(variable, dictionary.set_index("variable")["label"].get(variable, variable))


def grid_columns(grid):
    """(variable, years with values) of the continuous / classed columns of a map grid."""
    out = []
    for c in grids[grid]["variables"]:
        if isinstance(c, str):
            out.append(c)
        elif "variable" in c:
            out.append(c["variable"])
    return out


def lc(text):
    """Lower-case the first letter unless the word is an acronym (PM2.5, NO2, ICU)."""
    return text[0].lower() + text[1:] if len(text) > 1 and text[1].islower() else text


def values_unit(values, unit):
    sep = "" if str(unit).startswith("%") else " "
    return f"{arrow(values)}{sep}{unit}"


def median_line(grid):
    """'label: median a → b → c unit (years)' for every column of a grid, over the years with values; the P95 when
    every median is 0 (rare land uses)."""
    years = [int(y) for y in grids[grid]["years"]]
    parts = []
    for v in grid_columns(grid):
        vals = [(y, stat(v, y), stat(v, y, "p95")) for y in years]
        vals = [t for t in vals if np.isfinite(t[1])]
        if not vals:
            continue
        unit = dictionary.set_index("variable")["unit"].get(v, "")
        ys = "/".join(str(y) for y, _, _ in vals)
        if all(m == 0 for _, m, _ in vals):
            parts.append(f"{lc(label(v))}: median 0, P95 {values_unit([p for _, _, p in vals], unit)} ({ys})")
        else:
            parts.append(f"{lc(label(v))}: {values_unit([m for _, m, _ in vals], unit)} ({ys})")
    return "; ".join(parts)


# ---------------------------------------------------------------------------------------------------------------
# Report
# ---------------------------------------------------------------------------------------------------------------
r = Report("Brazil exposome atlas",
           subtitle=f"Municipal exposome of Brazil's 5,570 municipalities, census years "
                    f"{', '.join(map(str, YEARS))}, linked to DATASUS health outcomes",
           code_files=list(inp.code))

n_mun = names["mun"].nunique()
n_vars = len(dictionary)
n_layers = dictionary["layer"].nunique()
r.md(f"""This report describes, step by step, how the **municipal exposome atlas of Brazil** is built from public
data and what it shows so far. The atlas is meant for researchers who want to relate where people live
(climate, socioeconomic conditions, education, demography, health care, land use, air pollution, disasters) to
health outcomes recorded by the Brazilian public health information systems (DATASUS). It has two parts:

1. **The exposome** ({n_layers} layers, {n_vars} variables): one table per layer, keyed on the municipality and the
   census year, assembled into one long table and a variable dictionary. A subset of the variables is mapped,
   correlated and summarised with a multiple factor analysis.
2. **Outcomes**, one group at a time: **neurodegenerative diseases** (dementia, Alzheimer disease, Parkinson disease
   and related outcomes) from deaths (SIM) and SUS hospital admissions (SIH):
   standardised ratios per municipality and period, trends, age–period–cohort models, socioeconomic gradients, and
   exposome-wide association studies of their change over time with a set of robustness checks.

Everything is produced by one Snakemake workflow (`Snakefile`, settings in `config.yaml`). The code that drew each
figure is behind its "Show code" button.""")
r.kpis([(f"{n_mun:,}", "municipalities"),
        (f"{n_layers}", "exposome layers"),
        (f"{n_vars}", "exposome variables"),
        (f"{n_values:,}", "municipal values"),
        (", ".join(map(str, YEARS)), "census years")])

# ---- Data -------------------------------------------------------------------------------------------------------
r.h2("Unit, key and reference years")
n_uf = regions["uf"].nunique()
r.md(f"""The unit is the **municipality** in the current IBGE division ({n_mun:,} municipalities in {n_uf} states
and 5 regions; boundaries from the IBGE mesh API). Every table is joined on the **6-digit IBGE code**, the format
used by DATASUS. The reference years are the **census years {', '.join(map(str, YEARS))}**. A source without a value
in a census year contributes the mean of a window around it (± {cfg['climate']['window']} years for climate and
PM2.5, for example) or its nearest edition (Censo Agropecuário 2006 for 2010 and 2017 for 2022; CNES in July of 2010
and 2022). Sources that start after 2000 (CNES, SISVAN, SINAN, fire hotspots) leave 2000 empty instead of borrowing a
later year.

Raw files (death records, satellite grids, census tables) stay outside the repository. Only aggregated municipal
tables are versioned. Analyses read the tables in `data/` and `results/`; only the build steps read the raw
sources.""")

r.h2("Exposome layers")
lay = []
for layer, d in dictionary.groupby("layer", sort=False):
    yrs = sorted({int(y) for ys in d["years"].dropna() for y in str(ys).split(", ") if y.strip().isdigit()})
    lay.append({"layer": layer,
                "domains": ", ".join(dict.fromkeys(d["domain"])),
                "variables": len(d),
                "time-varying": int((d["time_varying"] == "yes").sum()),
                "census years with data": ", ".join(map(str, yrs))})
lay = pd.DataFrame(lay)
tv = dictionary["time_varying"].value_counts()
r.md(f"""Each layer is one table (`results/layer_<layer>.tsv`: municipality, census year, one column per variable)
with its own dictionary of statistics per year (`results/layer_<layer>_variables.tsv`). The layers are stacked in
`results/exposome_long.tsv` ({n_values:,} non-missing values) and described in `results/exposome_dictionary.tsv`
(layer, domain, label, unit, years, municipalities per year, source and notes). Of the {n_vars} variables,
{tv.get('yes', 0)} change between census years, {tv.get('no', 0)} are time-invariant (geography and 1991–2020
climate normals) and {tv.get('single year', 0)} exist in a single census year.""")
r.table(lay, "Exposome layers, computed from `results/exposome_dictionary.tsv`.")
r.table(dictionary[["variable", "layer", "domain", "label", "unit", "years"]
                   + [f"n_{y}" for y in YEARS]],
        "Variable dictionary: municipalities with a value per census year (sources and notes per year are in "
        "`results/exposome_dictionary.tsv`).", collapsed=True)
r.md("""The main sources are the Atlas of Human Development (2000, 2010) and the Census 2022 tables (SIDRA) for the
socioeconomic variables; the census colour-or-race tables; the IPEA social vulnerability index and the CIDACS
deprivation index; CNES, SIA, SI-PNI and SISVAN (DATASUS) for health care and nutrition; MapBiomas, satellite PM2.5
(ACAG/WashU) and NO2 (Anenberg et al.), INPE fire hotspots, the Censo Agropecuário and SINAN for land use, air and
pesticides; the BR-DWGD gridded weather data and WorldClim for climate and altitude; and the Atlas Digital de
Desastres for disasters. The README has one row per source (period available and used, processing, caveats).""")

# Pesticide sources: why SISAGUA is not a layer
br = pest[pest["scope"] == "Brazil"].set_index("indicator")
r.h3("Drinking-water pesticides (SISAGUA): evaluated and not used")
monitored = br.loc["monitored", "mean"] if "monitored" in br.index else np.nan
r.md(f"""Pesticide results of treated drinking water (SISAGUA, 2020–2024) were checked as a possible pesticide
exposure. Only {100 * monitored:.0f}% of the municipalities were monitored, most numeric "detections" equal the
laboratory limit or come from samples in which nearly every pesticide was "quantified", and the municipal detection
rate does not follow farm pesticide use from the Censo Agropecuário 2017 (Spearman below). The pesticide layer
therefore uses the Censo Agropecuário and the SINAN poisoning notifications only.""")
r.table(br.reset_index()[["indicator", "municipalities", "median", "mean",
                          "spearman_pesticide_share", "spearman_pesticide_density"]],
        "SISAGUA indicators (Brazil) and their Spearman correlation with the share of farm establishments that used "
        "pesticides and their density (Censo Agropecuário 2017).", digits=3, collapsed=True)

# ---- Population ---------------------------------------------------------------------------------------------------
r.h2("Population")
pb = pyramids[pyramids["area"] == "Brazil"]
under15 = [pb[(pb["year"] == y) & (pb["age_group"] < 15)]["share_pct"].sum() for y in YEARS]
over65 = [pb[(pb["year"] == y) & (pb["age_group"] >= 65)]["share_pct"].sum() for y in YEARS]
last = YEARS[-1]
pl = pyramids[pyramids["year"] == last]
reg_u15 = pl[pl["age_group"] < 15].groupby("area")["share_pct"].sum()
reg_o65 = pl[pl["age_group"] >= 65].groupby("area")["share_pct"].sum()
reg_u15 = reg_u15.drop("Brazil")
reg_o65 = reg_o65.drop("Brazil")
r.md(f"""Denominators come from the DATASUS **POPSVS** estimates (Ministry of Health / IBGE): population by
municipality, sex and single year of age (80+ open), 2000–2024, kept in the repository in 5-year age groups. Brazil
aged quickly: the share under 15 fell {arrow(under15)}% and the share aged 65+ rose {arrow(over65)}% between
{YEARS[0]} and {last}. In {last} the youngest region was the {reg_u15.idxmax()} ({num(reg_u15.max())}% under 15,
{num(reg_o65[reg_u15.idxmax()])}% aged 65+) and the oldest the {reg_o65.idxmax()} ({num(reg_o65.max())}% aged 65+).
Bars are shares of each area's total population so that areas of different size compare by shape; the region
panels carry Brazil's pyramid of the same year as a grey outline.""")
for y in YEARS:
    figure(f"plots/population_pyramid_{y}.png",
           f"Population by sex and 5-year age group, Brazil and regions, {y} (POPSVS).",
           code=["population_pyramid"])

# ---- Maps ---------------------------------------------------------------------------------------------------------
r.h2("Maps of the exposome")
r.md(f"""A subset of the exposome is drawn as municipal maps, one set per theme, with one row per census year. These
**mapped variables are also the analysis set** used by the correlations, the multiple factor analysis and the
outcome models. Most columns are drawn in **quintile classes** whose cut points are pooled over the rows, so the
same colour means the same range in every year; a zero class is added when many municipalities have no value above
zero (no hospital beds, no mining). PM2.5 and climate use a continuous diverging scale whose white point is
Brazil's population-weighted mean. Every panel prints Brazil's value and range for its year. The values drawn are in
`results/maps_data.xlsx` (one sheet per census year, with the class of each municipality). The medians quoted below
are municipal medians (each municipality counts once), from the layer dictionaries.""")

alt_med, alt_p5, alt_p95 = (stat("altitude_mean", YEARS[0], c) for c in ("median", "p5", "p95"))
r.h3("Altitude")
r.md(f"""Mean altitude of the municipality (WorldClim 2.1, 30 arc-second cells inside the polygon): municipal median
{num(alt_med)} m (P5 {num(alt_p5)}, P95 {num(alt_p95)} m). Fixed classes (`maps.altitude_breaks`).""")
figure("plots/altitude_municipality_map.png", "Mean altitude per municipality (WorldClim 2.1, SRTM-derived).")

GRID_TEXT = {
    "climate": "Climate of each census-year window from the BR-DWGD gridded data (0.1°, area-weighted mean over the "
               "municipality). Each column has one colour scale shared by the three periods.",
    "socioeconomic": "Income, poverty and sanitation. 2000 and 2010 come from the Atlas of Human Development "
                     "(census microdata), 2022 from the Census 2022 tables; income is in R$ of August 2010 in every "
                     "year. Garbage collection covers urban households in the Atlas and all households in 2022, so "
                     "part of its 2022 fall is definition. Inadequate water and sewage has no 2022 equivalent.",
    "education": "Illiteracy (15+) and completed primary and higher education (25+).",
    "demography": "Ageing, population density (over the official IBGE area), formal work, urban population "
                  "(2000 and 2010 only) and the predominant colour or race. Formal work in 2022 is the share of "
                  "workers contributing to social security, a slightly different definition.",
    "health": "Health care and nutrition around 2010 and 2022 (no CNES, SISVAN or SIA data around 2000): hospital "
              "beds, infant vaccination coverage (2010 only), adult obesity among SISVAN users, and SUS Pap smears "
              "and mammograms per woman of the target age. SISVAN coverage grew from about 6% to 17% of adults, so "
              "part of the rise in obesity is a broader sample.",
    "health_access": "Doctors per 1,000 inhabitants and the great-circle distance to the nearest municipality with "
                     "ICU beds, a CT scanner or an oncology centre (CNES, July of the census year).",
    "land_use": "MapBiomas Collection 11 land cover of the census year, as % of the municipal area.",
    "air": "PM2.5 (satellite), surface NO2, fire hotspots and confirmed pesticide poisonings (SINAN).",
}
for grid in grids:
    g = grids[grid]
    r.h3(g["title"].split(" by municipality")[0])
    r.md(f"""{GRID_TEXT.get(grid, '')} Municipal medians, {median_line(grid)}.""")
    figure(f"plots/{grid}_municipality_map.png", g["title"] + ". " + " ".join(str(g.get("note", "")).split()),
           code=["grid_municipality_map"])

# ---- Correlations -----------------------------------------------------------------------------------------------
r.h2("Correlations between the mapped variables")
marked_effects = cfg["maps"]["correlation"]["mark_effect"]
cs = (corr.groupby("year")
      .agg(variables=("var1", lambda s: len(set(s) | set(corr.loc[s.index, "var2"]))),
           pairs=("rho", "size"),
           strong=("rho", lambda x: int((x.abs() > 0.7).sum())),
           significant=("q_spatial", lambda q: int((q < cfg["exposome"]["alpha"]).sum())),
           marked=("marked", "sum"),
           median_n_eff=("n_eff", "median"))
      .reset_index())
CORR_P = {str(k): [int(y) for y in v] for k, v in cfg["maps"]["correlation"]["periods"].items()}


def corr_period(label):
    ys = CORR_P[label]
    return (f"the {ys[0]} census" if len(ys) == 1 else
            f"{label.replace('-', '–')} (mean of the {' and '.join(map(str, ys))} censuses)")


cs["year"] = cs["year"].astype(str)
cs = cs.set_index("year").loc[list(CORR_P)].reset_index().rename(columns={"year": "period"})
y_mid = list(CORR_P)[0]
c_mid = cs.set_index("period").loc[y_mid]
r.md(f"""Spearman correlations between the mapped variables (pairwise complete municipalities) in the two periods of
the outcome analyses instead of one matrix per census year: the initial exposome, {corr_period(list(CORR_P)[0])}, which
is the one used by every ExWAS, and the final one, {corr_period(list(CORR_P)[-1])}.
Neighbouring municipalities are alike, so a naive test treats thousands of municipalities as independent and calls
almost every correlation significant. The tests use **Dutilleul's modified t test**: an effective sample size
(n<sub>eff</sub>) computed from the spatial autocorrelation of both variables (Moran's I of the ranks in distance
classes), then Benjamini–Hochberg over the pairs of the period. In {y_mid.replace('-', '–')}, {int(c_mid['strong'])} of
{int(c_mid['pairs'])} pairs had |ρ| > 0.7, but only {int(c_mid['significant'])} were spatially significant (median
n<sub>eff</sub> {num(c_mid['median_n_eff'])} instead of ~5,570): strong correlations that follow the same
north–south gradient are often not significant once spatial structure is accounted for. In the figures, bold =
spatial q < {cfg['exposome']['alpha']} and an asterisk = significant with at least a
{marked_effects[0]} effect (|ρ| ≥ 0.1).""")
r.table(cs, "Correlations per period (from `results/maps_correlation.tsv`): strong = |ρ| > 0.7; significant "
            "= spatial q < 0.05; marked = significant with |ρ| ≥ 0.1.", digits=3)
top = (corr[corr["marked"]].assign(abs_rho=lambda d: d["rho"].abs())
       .sort_values(["year", "abs_rho"], ascending=[True, False]).groupby("year").head(5))
r.table(top.rename(columns={"year": "period"})[["period", "label1", "label2", "rho", "n_eff", "q_spatial"]],
        "The five strongest spatially significant correlations of each period.", digits=3)
for y in CORR_P:
    figure(f"plots/maps_correlation_{y}.png",
           f"Spearman correlations between the mapped variables, {corr_period(y)}; brackets group the variables by "
           f"map set.",
           code=["maps_correlation"])

# ---- MFA ----------------------------------------------------------------------------------------------------------
r.h2("Multiple factor analysis: how municipalities and states separate")
mf = cfg["maps"]["mfa"]
between = mfa_eig[(mfa_eig["analysis"] == "between") & (mfa_eig["component"] == 1)].set_index("year")
tot1 = mfa_eig[(mfa_eig["analysis"] == "total") & (mfa_eig["component"] == 1)].set_index("year")
win1 = mfa_eig[(mfa_eig["analysis"] == "within") & (mfa_eig["component"] == 1)].set_index("year")


def top_loadings(year, analysis, component=1, k=4):
    d = mfa_load[(mfa_load["year"] == year) & (mfa_load["analysis"] == analysis)
                 & (mfa_load["component"] == component) & (mfa_load["role"] == "active")]
    d = d.reindex(d["loading"].abs().sort_values(ascending=False).index).head(k)
    return ", ".join(f"{lc(label(v))} ({l:+.2f})"
                     for v, l in zip(d["variable"], d["loading"]))


gb = (mfa_groups[(mfa_groups["year"] == y_mid) & (mfa_groups["analysis"] == "total")
                 & (mfa_groups["component"] == 1)][["group", "between_share_pct"]]
      .sort_values("between_share_pct", ascending=False))
r.md(f"""The mapped variables of each census year were summarised with a **multiple factor analysis** (MFA): each
map set is a group, and its variables are weighted by 1 / the first eigenvalue of the group's own principal
component analysis, so a set with many redundant variables does not dominate. Variables enter as weighted ranks,
municipalities are weighted by the {mf['weights'][mf['weight']].lower()}, missing values (≤
{num(mfa_eig['imputed_pct'].max())}%) are imputed iteratively, and the analysis is split into **between states**
(each municipality replaced by its state mean) and **within states** (deviation from it). The aim is to see how
municipalities and states separate or come closer across the census years.

- **Between states** carries {arrow(between['inertia_share_pct'].reindex(YEARS))}% of the total inertia
  ({', '.join(map(str, YEARS))}). By map set in {y_mid}: {', '.join(f"{g} ({num(s)}%)" for g, s in zip(gb['group'], gb['between_share_pct']))}.
- **Total dimension 1** ({arrow(tot1['variance_pct'].reindex(YEARS))}% of the variance) is a socioeconomic
  gradient; strongest loadings in {y_mid}: {top_loadings(y_mid, 'total')}.
- **Within states, dimension 1** ({arrow(win1['variance_pct'].reindex(YEARS))}%) is an urban–rural axis; in
  {y_mid}: {top_loadings(y_mid, 'within')}.""")
figure("plots/maps_mfa_groups.png",
       "MFA group summary per census year: contribution of each map set to the first dimensions, share of each "
       "set's inertia that lies between states, and RV coefficients between sets (total ↙, within states ↗).")
figure("plots/maps_mfa_scores_2d.png",
       "MFA scores on dimensions 1 and 2: rows = census years; columns = total, between states (one point per "
       "state) and within states; colours = regions.")

# ---- Neurodegenerative outcomes ------------------------------------------------------------------------------------
defs = outcomes["definitions"]
labels = {k: v["label"] for k, v in defs.items()}
labels.update({k: v["label"] for k, v in outcomes["negative_controls"].items()})
adm = cfg["admissions"]
ADM_P = [f"{a}-{b}" for a, b in adm["map_periods"]]
DTH_P = [f"{a}-{b}" for a, b in outcomes["map_periods"]]
dp1, dp2 = outcomes["change"]["periods"]
ap1, ap2 = adm["change"]["periods"]
alpha = outcomes["exwas"]["alpha"]
mark = outcomes["exwas"]["mark_min_rr"]


def T(name):
    return tsv(os.path.join("results", NEURO, f"{name}.tsv"))


def nfig(stem, caption, marker=None):
    figure(f"plots/{NEURO}/{stem}.png", caption, code=[marker or stem.replace("admissions_", "")])


odef = T("outcome_definitions")
r.h2("Outcome: neurodegenerative diseases")
r.md(f"""Two DATASUS systems give the outcomes: **deaths** from the Mortality Information System (SIM, 1996–2024;
underlying cause, or any line of the certificate) and **SUS hospital admissions** from the Hospital Information
System (SIH, {adm['change']['annual'][0]}–2024; AIH type 1, main diagnosis, or any diagnosis), both by municipality of
residence. Every analysis is run identically on both (same scripts, `params.source`), so that a finding seen in two
independent registration systems can be told from an artefact of one. Admissions cover only SUS-financed care and
mix disease, access to hospitals and dependence on SUS.

Besides the neurodegenerative outcomes, the list holds mixed dementia categories and three non-degenerative
comparators (multiple sclerosis, epilepsy, stroke), each tagged with a category.""")
r.table(odef[["outcome", "label", "category", "codes", "admissions"]],
        "Outcome definitions (`results/neurodegenerative_diseases/outcome_definitions.tsv`; deaths by underlying cause "
        "unless stated; admissions by main diagnosis).")

# -- SMR / SAR maps
r.h3("Standardised ratios and maps")
r.md(f"""Age is the main risk factor, so each municipality is compared with the events **expected** from the national
sex × 5-year-age rates of the same period applied to its population: the standardised mortality ratio (SMR, deaths)
or admission ratio (SAR, admissions) is observed / expected, 1 = the national level of that period. Small
municipalities have few expected events, so the maps show empirical Bayes ratios (Poisson–gamma, national prior).
The maps use the two periods of the change analyses: deaths {' and '.join(DTH_P)}, admissions {' and '.join(ADM_P)}
(the last stops before the COVID-19 surge).""")
reg_names = {"north": "North", "northeast": "Northeast", "center_west": "Center-West", "southeast": "Southeast",
             "south": "South"}


def region_table(df, pref, periods, unit_col):
    d = df[df["period"].isin(periods)].copy()
    d["outcome"] = d["outcome"].map(labels)
    cols = {f"{pref}_{k}": v for k, v in reg_names.items()}
    out = d[["period", "outcome", unit_col, *cols]].rename(columns={**cols, unit_col: "events"})
    out["events"] = out["events"].astype(int)
    return out


s_d = T("outcome_summary")
s_a = T("admissions_summary")
r.table(region_table(s_d, "smr", DTH_P, "deaths_used"), "Deaths used and SMR by region per period.", digits=2,
        collapsed=True)
r.table(region_table(s_a, "sar", ADM_P, "admissions_used"), "Admissions used and SAR by region per period.",
        digits=2, collapsed=True)
dd = s_d[s_d["outcome"] == "dementia"].set_index("period")
da = s_a[s_a["outcome"] == "dementia"].set_index("period")
r.md(f"""Dementia deaths show a steep north–south gradient that narrows: SMR North {arrow(dd['smr_north'].reindex(DTH_P))},
Northeast {arrow(dd['smr_northeast'].reindex(DTH_P))}, South {arrow(dd['smr_south'].reindex(DTH_P))}. Admissions
follow the same geography (dementia SAR South {arrow(da['sar_south'].reindex(ADM_P))}, Northeast
{arrow(da['sar_northeast'].reindex(ADM_P))}). "Richer = higher" is the opposite of the known epidemiology of
dementia: low ratios in the North and Northeast mostly reflect diagnosis, certification and access, and the
catch-up over time reflects better registration.""")
for stem in cfg["outcomes"]["smr_maps"]:
    nfig(stem, "Empirical Bayes SMR (deaths) in quintiles, rows = periods, columns = outcomes; cut points per outcome "
               "× period; grey = no variation to rank (prior variance ~0).")
    nfig("admissions_" + stem.replace("outcome_", ""), "The same for SUS admissions (SAR).")

# -- ASR and joinpoint
r.h3("Age-standardised rates and joinpoint trends")
jd, ja = T("joinpoint_aapc"), T("admissions_joinpoint_aapc")
asr = T("asr_by_year")


def aapc_table():
    a = jd[(jd["area"] == "Brazil") & (jd["sex"] == "all")][["series", "joinpoints", "aapc", "aapc_lo", "aapc_hi"]]
    b = ja[(ja["area"] == "Brazil") & (ja["sex"] == "all")][["series", "joinpoints", "aapc"]]
    m = a.merge(b, on="series", how="left", suffixes=("_deaths", "_admissions"))
    m.insert(1, "label", m["series"].map(lambda k: labels.get(k, k.replace("_", " "))))
    return m


ab = aapc_table().set_index("series")
asr_dem = asr[(asr["series"] == "dementia") & (asr["area"] == "Brazil") & (asr["sex"] == "all")].set_index("year")
y0, y1 = int(asr_dem.index.min()), int(asr_dem.index.max())
reg_aapc = jd[(jd["series"] == "dementia") & (jd["sex"] == "all") & (jd["area"] != "Brazil")].set_index("area")["aapc"]
r.md(f"""Age-standardised rates (Segi world standard) per year, {y0}–{y1}, for Brazil, the regions and each sex,
with joinpoint regression (log-linear segments, up to {outcomes['joinpoint']['max_joinpoints']} joinpoints chosen by
BIC) and the average annual percent change (AAPC). Reference series: ill-defined causes and all causes. The dementia
death rate went from {num(asr_dem.loc[y0, 'asr'])} to {num(asr_dem.loc[y1, 'asr'])} per 100,000 (AAPC
{num(ab.loc['dementia', 'aapc_deaths'])}%; joinpoints {ab.loc['dementia', 'joinpoints_deaths']}), Alzheimer
{num(ab.loc['alzheimer', 'aapc_deaths'])}%, Parkinson {num(ab.loc['parkinson', 'aapc_deaths'])}%, while ill-defined
causes fell {num(abs(ab.loc['ill_defined', 'aapc_deaths']))}% a year. The rise is fastest where registration was poorest
(dementia AAPC {', '.join(f'{k} {num(v)}%' for k, v in reg_aapc.items())}). Admissions grow much less (dementia AAPC
{num(ab.loc['dementia', 'aapc_admissions'])}%, Alzheimer {num(ab.loc['alzheimer', 'aapc_admissions'])}%): death
certificates, not hospital care, carry most of the rise.""")
r.table(aapc_table(), "AAPC (%) of the age-standardised rates, Brazil, deaths (with 95% CI) and SUS admissions.",
        digits=2, collapsed=True)
nfig("asr_joinpoint", "Age-standardised death rates and joinpoint fits, Brazil and regions.")
nfig("joinpoint_aapc", "AAPC of the death rates by area and sex.")
nfig("admissions_asr_joinpoint", "Age-standardised SUS admission rates and joinpoint fits.")

# -- APC
r.h3("Age–period–cohort")
apc = T("apc_summary")
ad = apc[(apc["area"] == "Brazil") & (apc["sex"] == "all")].set_index("series")
ld = T("apc_local_drifts")
ldd = ld[(ld["series"] == "dementia") & (ld["area"] == "Brazil") & (ld["sex"] == "all")]
r.md(f"""POPSVS stops at 80+, so the age–period–cohort model uses IBGE population projections by state to 90+ and SIM
deaths re-read by state, ages {apc['ages'].iloc[0]}, 5-year periods and cohorts (estimable functions: net drift,
local drifts, period and cohort RR). Net drift of the death rates: dementia {num(ad.loc['dementia', 'net_drift'])}%
a year, Alzheimer {num(ad.loc['alzheimer', 'net_drift'])}%, Parkinson {num(ad.loc['parkinson', 'net_drift'])}%,
ill-defined causes {num(ad.loc['ill_defined', 'net_drift'])}% a year. The local drift of dementia rises with age
({num(ldd['local_drift'].iloc[0])}% at {ldd['age_group'].iloc[0]} → {num(ldd['local_drift'].iloc[-1])}% at
{ldd['age_group'].iloc[-1]}): a period effect concentrated in the oldest, the signature of certification catching
up rather than of younger cohorts carrying more risk.""")
nfig("apc_effects", "Age–period–cohort effects of the death rates (age curve, period and cohort RR, local drifts).")
nfig("admissions_apc_effects", "The same for SUS admissions.")

# -- fifths
r.h3("Socioeconomic gradient: ratio by income and illiteracy fifth")
f5 = T("smr_fifth_summary")
f5a = T("admissions_smr_fifth_summary")
fb = f5[(f5["area"] == "Brazil") & (f5["variable"] == "income_per_capita")].set_index(["outcome", "period"])
fa = f5a[(f5a["area"] == "Brazil") & (f5a["variable"] == "income_per_capita")].set_index(["outcome", "period"])
within = f5[(f5["outcome"] == "dementia") & (f5["variable"] == "income_per_capita") & (f5["period"] == DTH_P[-1])
            & f5["area"].isin(["South", "Southeast"])].set_index("area")["ratio_top_bottom"]
r.md(f"""Municipalities are cut into population-weighted fifths of income per capita and of illiteracy of the census
year at or before the start of each period, over Brazil and within each region. Dementia SMR of the richest /
poorest fifth: {arrow([fb.loc[('dementia', p), 'ratio_top_bottom'] for p in DTH_P])} ({' → '.join(DTH_P)}), while
ill-defined causes among the deaths of the poorest fifth went {arrow([fb.loc[('dementia', p), 'ill_defined_bottom'] for p in DTH_P])}%.
The gradient persists within the South and Southeast ({', '.join(f'{k} {num(v)}' for k, v in within.items())}) and
for admissions (dementia SAR {arrow([fa.loc[('dementia', p), 'ratio_top_bottom'] for p in ADM_P])}).""")
nfig("smr_by_fifth", "SMR by fifth of income per capita and illiteracy, Brazil, per period.")
nfig("smr_fifth_ratio_regions", "Richest / poorest fifth SMR ratio within each region.")
nfig("admissions_smr_by_fifth", "SAR by fifth, SUS admissions.")

# -- sex
r.h3("Sex")
het = T("exwas_sex_heterogeneity")
heta = T("admissions_exwas_sex_heterogeneity")
sr = T("asr_sex_ratio")
srb = sr[(sr["area"] == "Brazil") & (sr["rate"] == "asr")]
fm = {o: srb[srb["series"] == o].sort_values("year")["ratio_female_male"].iloc[[0, -1]].tolist()
      for o in ["dementia", "alzheimer", "parkinson"]}
r.md(f"""Observed / expected and the change ExWAS were refitted within each sex (national rates of that sex) and the
log RRs compared with a z test (Benjamini–Hochberg). Exposures whose association differs between sexes:
{int(het['heterogeneous'].sum())} for deaths ({', '.join(sorted(set(het.loc[het['heterogeneous'], 'outcome'].map(labels))))
or 'none'}), {int(heta['heterogeneous'].sum())} for admissions. Female / male age-standardised death rate ratio,
first → last year: dementia {arrow(fm['dementia'])}, Alzheimer {arrow(fm['alzheimer'])}, Parkinson
{arrow(fm['parkinson'])}.""")
nfig("exwas_sex_comparison", "Change ExWAS RR in women vs men (deaths); outlined = heterogeneous.")

# -- Change ExWAS
r.h3("Change ExWAS")
yr = str(outcomes["exwas"]["exposome_years"][0])
r.md(f"""An exposome-wide association study (ExWAS) of the **change** of each outcome, rather than its level, asks
whether the exposome predicts where the ratio grew or fell. Exposome = **mean of the 2000 and 2010 censuses** per
municipality (variables with one census year keep it); exposures = the mapped variables (z-scored; log first when
very skewed). Change between {dp1[0]}–{dp1[1]} and {dp2[0]}–{dp2[1]} (deaths) or {ap1[0]}–{ap1[1]} and
{ap2[0]}–{ap2[1]} (admissions): binomial model of the events of the second period out of both, offset
log(E₂ / E₁), adjusted for the change in registration (deaths: % ill-defined causes of all deaths; admissions:
all-cause SUS admission O/E) and state fixed effects, standard errors clustered by state. RR = ratio of the final /
initial ratio per SD of the exposure. Benjamini–Hochberg within outcome; marked = q < {alpha} and RR ≥ {mark} or ≤
1/{mark}.""")
exd = T("exwas_outcomes_change")
exa = T("admissions_exwas_outcomes_change")


def count(ex):
    e = ex[~ex["baseline"].astype(bool)]
    c = e.groupby("outcome").agg(exposures=("exposure", "size"), significant=("q_bh", lambda q: int((q < alpha).sum())),
                                 marked=("marked", "sum"))
    return c


cn = count(exd).join(count(exa), lsuffix="_deaths", rsuffix="_admissions").reindex(list(defs))
cn.insert(0, "label", [labels[o] for o in cn.index])
r.table(cn.reset_index(), "Exposures tested, significant and marked, deaths and SUS admissions.", collapsed=True)


def ex_text(ex, o, k=4):
    d = ex[(ex["outcome"] == o) & ex["marked"]]
    up = d[d["rr"] > 1].sort_values("rr", ascending=False).head(k)
    down = d[d["rr"] < 1].sort_values("rr").head(k)
    f = lambda t: ", ".join(f"{lc(l)} ({num(v)})" for l, v in zip(t["label"], t["rr"]))
    parts = ([f"higher with {f(up)}"] if len(up) else []) + ([f"lower with {f(down)}"] if len(down) else [])
    return "; ".join(parts) if parts else "none marked"


r.md(f"""Dementia and Alzheimer grow faster in poorer municipalities. Deaths, dementia: {ex_text(exd, 'dementia')}.
Alzheimer: {ex_text(exd, 'alzheimer')}. Admissions, dementia: {ex_text(exa, 'dementia')}. Parkinson disease has
{int(cn.loc['parkinson', 'marked_deaths'])} marked exposures for deaths and multiple sclerosis
{int(cn.loc['multiple_sclerosis', 'marked_deaths'])}.""")
nfig("exwas_outcomes_change", "Change ExWAS of the deaths: RR per SD of each mapped variable; * = marked; columns "
                              "grouped by outcome category.")
nfig("admissions_exwas_outcomes_change", "Change ExWAS of the SUS admissions.")

# -- Robustness
r.h3("Is the socioeconomic axis only registration?")
r.md("""The socioeconomic associations could be the catching-up of diagnosis and certification in poorer places.
Six checks, each run on deaths and admissions.""")
rs10 = T("exwas_outcomes_change_restricted_10")
rs5 = T("exwas_outcomes_change_restricted_5")
pv = {k: t[(t["outcome"] == o) & (t["exposure"] == "poverty")]["rr"].iloc[0]
      for k, t in (("all", exd), ("10", rs10), ("5", rs5)) for o in ["dementia"]}
pva = {k: t[(t["outcome"] == "alzheimer") & (t["exposure"] == "poverty")]["rr"].iloc[0]
       for k, t in (("all", exd), ("10", rs10), ("5", rs5))}
nmun = {k: int(t[t["outcome"] == "dementia"]["n"].median()) for k, t in (("10", rs10), ("5", rs5))}
lim = outcomes["exwas"]["restrict_ill_defined"]
r.md(f"""**1. Well-registered municipalities only.** Refit in municipalities with < {lim[0]}% ({nmun['10']:,}
municipalities with dementia deaths) or < {lim[1]}% ({nmun['5']:,}) of all deaths from ill-defined causes in the
initial period. Poverty RR, dementia deaths {num(pv['all'])} → {num(pv['10'])} → {num(pv['5'])}; Alzheimer
{num(pva['all'])} → {num(pva['10'])} → {num(pva['5'])}: the axis does not weaken where registration was already
good.""")
nfig("exwas_outcomes_change_restricted_10", f"Change ExWAS of the deaths, municipalities with < {lim[0]}% ill-defined "
                                            "deaths in the initial period.", "exwas_outcomes_change")
conc = T("exwas_source_concordance")
exlab = dict(zip(exd["exposure"], exd["label"]))


def rep_labels(text):
    """'poverty 1.51/2.59; ...' -> 'poverty (RR 1.51 deaths, 2.59 admissions), ...' with labels."""
    out = []
    for part in str(text).split("; "):
        e, v = part.rsplit(" ", 1)
        a, b = v.split("/")
        out.append(f"{lc(exlab.get(e, e))} ({a} / {b})")
    return ", ".join(out) + " (RR deaths / admissions)"

cc = conc[conc["version"] == "all"].set_index("outcome")
cc10 = conc[conc["version"] == f"restricted_{lim[0]}"].set_index("outcome")
r.md(f"""**2. Deaths vs admissions.** Two independent systems agree for dementia and Alzheimer (correlation of the log
RRs {num(cc.loc['dementia', 'corr_log_rr'])} / {num(cc.loc['alzheimer', 'corr_log_rr'])}; {num(cc10.loc['dementia', 'corr_log_rr'])} /
{num(cc10.loc['alzheimer', 'corr_log_rr'])} in well-registered municipalities; exposures marked in both in the same
direction for Alzheimer: {rep_labels(cc.loc['alzheimer', 'replicated_exposures'])}; none opposite) and not for the other outcomes (Parkinson
{num(cc.loc['parkinson', 'corr_log_rr'])}, multiple sclerosis {num(cc.loc['multiple_sclerosis', 'corr_log_rr'])},
stroke {num(cc.loc['stroke', 'corr_log_rr'])}).""")
nfig("exwas_source_concordance", "Change ExWAS RR of each exposure, deaths vs SUS admissions, one panel per outcome.")
nc = T("exwas_negative_controls")
ncr = T("exwas_negative_controls_rr")
pov = ncr[(ncr["exposure"] == "poverty") & (ncr["source"] == "deaths")].set_index("outcome")["rr"]
ncd = nc[(nc["source"] == "deaths") & (nc["case"] == "dementia")]
r.md(f"""**3. Control outcomes.** The same model for outcomes outside the neurological set at ages 60+ (all causes,
defined causes, ischaemic heart disease, cancer, external causes) and stroke. They share the direction (correlation
with dementia {num(ncd['corr_log_rr'].min())}–{num(ncd['corr_log_rr'].max())}) but not the strength: poverty RR,
deaths: dementia {num(pov['dementia'])}, Alzheimer {num(pov['alzheimer'])}, all causes {num(pov['all_causes'])},
ischaemic heart {num(pov['ischaemic_heart'])}, cancer {num(pov['cancer'])}, external causes {num(pov['injuries'])}.
Part of the gradient is a general convergence of poorer municipalities; most of it is specific to dementia.""")
nfig("exwas_negative_controls", "Dementia and Alzheimer change ExWAS next to the control outcomes.")
mx = T("exwas_outcomes_change_mixtures")
mxa = T("admissions_exwas_outcomes_change_mixtures")
mxc = T("exwas_outcomes_change_mixtures_controls")
ps_ = lambda t, o, s: t[(t["outcome"] == o) & (t["set"] == s)]["psi_rr"].iloc[0]
r.md(f"""**4. Mixtures (quantile g-computation).** Each set (socioeconomic, health-care supply, environment, whole
exposome) in quartiles in one change model, members oriented so that higher = more deprivation / less supply; psi =
RR when the whole set rises one quartile. Socioeconomic deprivation: dementia / Alzheimer deaths
{num(ps_(mx, 'dementia', 'socioeconomic'))} / {num(ps_(mx, 'alzheimer', 'socioeconomic'))}, admissions
{num(ps_(mxa, 'dementia', 'socioeconomic'))} / {num(ps_(mxa, 'alzheimer', 'socioeconomic'))}; control outcomes
{num(mxc[mxc['set'] == 'socioeconomic']['psi_rr'].min())}–{num(mxc[mxc['set'] == 'socioeconomic']['psi_rr'].max())};
Parkinson {num(ps_(mx, 'parkinson', 'socioeconomic'))}. The whole-exposome mixture is unstable (strongly correlated
members cancel).""")
nfig("exwas_mixtures", "Quantile g-computation: psi per set and outcome (deaths and admissions) and the weights of "
                       "the socioeconomic set.")
nl = T("exwas_outcomes_change_nonlinear")
cv = T("exwas_outcomes_change_nonlinear_curves")
c = cv[(cv["outcome"] == "dementia") & (cv["exposure"] == "poverty")].set_index(["model", "percentile"])["rr"]
r.md(f"""**5. Shape.** Natural cubic spline (4 df) vs linear for each exposure (quasi-likelihood F test, ΔQAIC). With
~5,000 municipalities most exposures of the frequent outcomes test non-linear (dementia
{int(nl[nl['outcome'] == 'dementia']['nonlinear'].sum())} of {int((nl['outcome'] == 'dementia').sum())}), so the
shapes matter: the socioeconomic curves rise up to about the 75th percentile and flatten (dementia vs the median
municipality, poverty P1 {num(c[('spline', 1.0)])}, P75 {num(c[('spline', 75.0)])}, P99 {num(c[('spline', 99.0)])};
linear P99 {num(c[('linear', 99.0)])}), so the linear ExWAS overstates the poorest extreme.""")
nfig("exwas_outcomes_change_nonlinear", "Exposure-response curves of the change (deaths), spline with 95% CI and "
                                        "linear.", "exwas_change_nonlinear")
va = T("exwas_outcomes_change_variance")
vaa = T("admissions_exwas_outcomes_change_variance")
vv = lambda t, o, s, sch="random": t[(t["outcome"] == o) & (t["set"] == s) & (t["scheme"] == sch)
                                     & t["added_to"].isna()]["r2"].iloc[0]
r.md(f"""**6. Variance explained.** Share of the extra-binomial variance of the change explained (beta-binomial
R² = 1 − ρ(set) / ρ(null), 10-fold cross-validated). Dementia deaths: state + registration adjuster
{num(vv(va, 'dementia', 'State + adjuster'))}, exposome {num(vv(va, 'dementia', 'Exposome'))}, everything
{num(vv(va, 'dementia', 'Exposome + state + adjuster'))}; exposome in unseen states (leave one state out)
{num(vv(va, 'dementia', 'Exposome', 'leave_one_state_out'))}. The exposome captures the same geography as state and
registration and adds little beyond them. Admissions: everything {num(vv(vaa, 'dementia', 'Exposome + state + adjuster'))}
for dementia.""")
nfig("exwas_outcomes_change_variance", "Cross-validated variance of the change explained by predictor set (deaths).",
     "exwas_change_variance")
r.md("""**Reading.** The socioeconomic axis of dementia and Alzheimer survives good registration, replicates in an
independent system, is 2–4 times stronger than in other causes of old-age death and holds as a block. Diagnosis and
certification of dementia in particular (rather than ill-defined causes in general) and competing mortality remain
possible explanations; these data cannot separate them from risk.""")

# -- Diagnosis and certification
dg = outcomes["diagnosis"]
CP = [f"{a}-{b}" for a, b in dg["ceaf_periods"]]
cf = T("ceaf_fifths").set_index(["period", "outcome", "fifth"])
cco = T("ceaf_correlation").set_index(["period", "outcome"])
cr = T("ceaf_rates")
cr = cr[cr["area"] == "Brazil"].set_index(["outcome", "year"])["rate"]
alz = cr.loc["alzheimer"]
ds = T("exwas_change_diagnosis_summary").set_index(["outcome", "model"])
dc = T("exwas_change_diagnosis_covariates").set_index(["outcome", "model", "covariate"])
cfi = T("certificate_fifths").set_index(["period", "group", "fifth"])
cl = T("certificate_lines")
cl = cl[(cl["period"] == CP[-1]) & (cl["outcome"] == "alzheimer") & (cl["role"] == "underlying") & (cl["line"] == "A")]
cl = cl.sort_values("pct", ascending=False).head(3)
r.h3("Diagnosis and certification")
r.md(f"""If poorer municipalities had fewer dementia deaths only because dementia is diagnosed and certified less
there, an indicator of **diagnosed** disease that does not depend on the death certificate should show the same
deficit. Two sources were added.

**Drug dispensing (CEAF).** The Specialised Component of Pharmaceutical Assistance dispenses anti-dementia,
anti-parkinsonian and multiple-sclerosis drugs free of charge after a specialist diagnosis (SIA
APAC-medication files, {int(cr.index.get_level_values('year').min())}–{int(cr.index.get_level_values('year').max())}).
Unit: treated person-years (patient-drug-months / 12), standardised like the deaths (O/E from the national sex × age
rates; ages {dg['ceaf_outcomes']['alzheimer']}+ for the dementias and Parkinson) in {' and '.join(CP)}. Alzheimer
treatment peaked at {num(alz.max())} per 100,000 aged {dg['ceaf_outcomes']['alzheimer']}+ in {int(alz.idxmax())} and
fell to {num(alz.iloc[-1])} in {int(alz.index[-1])} (the number treated is flat while the older population grows).

In {CP[-1]} the treatment ratio has the **same income gradient as the deaths**, only steeper: Alzheimer O/E in the
poorest fifth {num(cf.loc[(CP[-1], 'alzheimer', 1), 'ceaf'])} (treatment) vs
{num(cf.loc[(CP[-1], 'alzheimer', 1), 'deaths'])} (deaths), in the richest
{num(cf.loc[(CP[-1], 'alzheimer', 5), 'ceaf'])} vs {num(cf.loc[(CP[-1], 'alzheimer', 5), 'deaths'])}; deaths per
treated person {num(cf.loc[(CP[-1], 'alzheimer', 1), 'deaths_per_treated'])} in the poorest fifth and
{num(cf.loc[(CP[-1], 'alzheimer', 5), 'deaths_per_treated'])} in the richest. Across municipalities the treatment
ratio follows the death ratio (Spearman {num(cco.loc[(CP[-1], 'alzheimer'), 'rho_ceaf_deaths'])} for Alzheimer,
{num(cco.loc[(CP[-1], 'dementia'), 'rho_ceaf_deaths'])} for dementia) much more than the admission ratio
({num(cco.loc[(CP[-1], 'alzheimer'), 'rho_ceaf_admissions'])} / {num(cco.loc[(CP[-1], 'dementia'), 'rho_ceaf_admissions'])}).""")
nfig("ceaf_treatment", f"CEAF treated person-years per 100,000 (Brazil and regions) and observed / expected by "
                       f"income fifth in {CP[-1]}: treatment, deaths and SUS admissions.")
r.table(T("ceaf_fifths"), "O/E by income fifth (1 = poorest; census 2010) of CEAF treatment, deaths and SUS "
        "admissions, and deaths per treated person (`ceaf_fifths.tsv`).", digits=3, collapsed=True)
r.md(f"""**Death certificates.** Place of death, medical assistance, autopsy and certifier by municipality, and the
codes written on each certificate line. Among deaths with Alzheimer disease as underlying cause in {CP[-1]},
{num(cfi.loc[(CP[-1], 'alzheimer', 1), 'home'])}% happened at home in the poorest income fifth and
{num(cfi.loc[(CP[-1], 'alzheimer', 5), 'home'])}% in the richest. The immediate cause (line A) is most often
{', '.join(f"{c} ({num(p_)}%)" for c, p_ in zip(cl['code'], cl['pct']))}.""")
nfig("certificate_indicators", "Death-certificate indicators per year: place of death, medical assistance, autopsy "
                               "and certifier, by cause group.")
r.md(f"""**Change ExWAS adjusted for diagnosis.** The death change model was refitted with the change in hospital
deaths and in medically assisted deaths (certificate), with the CEAF treatment ratio of both periods, and with both.
The certificate covariates barely move the results (Alzheimer marked exposures {int(ds.loc[('alzheimer', 'base'), 'marked'])} →
{int(ds.loc[('alzheimer', 'certificate'), 'marked'])}). Adjusting for treatment shrinks the log RRs to
{num(100 * ds.loc[('alzheimer', 'treatment'), 'median_log_rr_ratio'])}% (Alzheimer) and
{num(100 * ds.loc[('dementia', 'treatment'), 'median_log_rr_ratio'])}% (dementia) of the published ones (median):
poverty RR {num(ds.loc[('alzheimer', 'base'), 'poverty_rr'])} → {num(ds.loc[('alzheimer', 'treatment'), 'poverty_rr'])}
for Alzheimer and {num(ds.loc[('dementia', 'base'), 'poverty_rr'])} → {num(ds.loc[('dementia', 'treatment'), 'poverty_rr'])}
for dementia, marked exposures {int(ds.loc[('alzheimer', 'base'), 'marked'])} →
{int(ds.loc[('alzheimer', 'treatment'), 'marked'])} and {int(ds.loc[('dementia', 'base'), 'marked'])} →
{int(ds.loc[('dementia', 'treatment'), 'marked'])}. Municipalities with more treated patients in {CP[0]} had a
smaller later rise in deaths (RR per SD of the initial treatment ratio
{num(dc.loc[('alzheimer', 'treatment', 'ceaf_initial'), 'rr'])} for Alzheimer,
{num(dc.loc[('dementia', 'treatment', 'ceaf_initial'), 'rr'])} for dementia): where diagnosis was already in place,
there was less to catch up.

**Reading.** Diagnosed-and-treated disease is distributed like certified deaths, so a good part of the socioeconomic
gradient is access to diagnosis; it accounts for
{num(100 * (1 - ds.loc[('alzheimer', 'treatment'), 'median_log_rr_ratio']), 2)}–{num(100 * (1 - ds.loc[('dementia', 'treatment'), 'median_log_rr_ratio']), 2)}% of the
change associations (median log RR), not all of them.""")
nfig("exwas_change_diagnosis", "Change ExWAS of the deaths (largest marked associations): published model and the "
                               "models adjusted for certificate and CEAF treatment covariates.")

# -- Person-level risk model
pc = outcomes["prediction"]
PO = list(pc["outcomes"])
FITP, TRNP = "–".join(map(str, pc["fit_period"])), "–".join(map(str, pc["train_period"]))
pf = T("risk_model_performance").set_index(["outcome", "model", "scheme"])
pp = T("risk_model_percentiles")
pp = pp[pp["start_age"] == pc["map_age"]].set_index(["outcome", "sex", "percentile"])
pco = T("risk_model_coefficients")
plab = {o: outcomes["definitions"][o]["label"] for o in PO}
RM = pc["risk_model"]


def per(col, model, scheme, f=lambda x: x):
    return " / ".join(num(f(pf.loc[(o, model, scheme), col])) for o in PO)


def life(o, sex):
    q = pp.loc[(o, sex)]["lifetime_risk_pct"]
    return (f"{num(q['national rates'])}% at the national rates; {num(q['P5'])}%, {num(q['P50'])}% and "
            f"{num(q['P95'])}% in the municipalities at the 5th, 50th and 95th percentile")


r.h3("Person-level risk model")
r.md(f"""Can the exposome of the municipality of residence give a person's probability of dying from each disease?
With only age, sex and municipality known for each person, a person-level model is the same as a Poisson model on
the municipality × sex × age cells: deaths of {FITP} at ages {pc['min_age']}+, offset = national sex × age rate ×
person-years, predictors = the {pco['variable'].nunique()} mapped exposome variables (mean of the 2000 and 2010
censuses). It was fitted for {', '.join(plab[o] for o in PO)} and for all causes (the competing risk), and compared
with models holding only the state, the exposome plus the state, and exposome × sex and × age 80+ interactions.
Validation: {pc['folds']}-fold cross-validation by municipality, leaving one state out, and temporal (relative
risks estimated in {TRNP} applied to {FITP}).

**Discrimination is almost all age.** The overall AUC goes from
{per('auc', 'age_sex', 'cv')} (age and sex) to {per('auc', RM, 'cv')} with the exposome
({' / '.join(plab[o] for o in PO)}; cross-validated). Among people of the same age and sex the exposome AUC is
{per('auc_within', RM, 'cv')} (leaving one state out {per('auc_within', RM, 'leave_one_state_out')}; state alone
{per('auc_within', 'state', 'cv')}). The exposome explains {per('deviance_explained', RM, 'cv', lambda x: 100 * x)}%
of the municipal deviance left by the national age-sex rates (state alone
{per('deviance_explained', 'state', 'cv', lambda x: 100 * x)}%). Calibration slope: {per('calibration_slope', RM, 'cv')}
cross-validated, {per('calibration_slope', RM, 'temporal')} in the temporal test: differences between municipalities
are narrowing, so relative risks from an earlier period overstate them.""")
nfig("risk_model_performance", "Risk model: AUC within sex × age strata, municipal deviance explained and "
                               "cross-validated calibration by tenths of the predicted relative risk.")
r.table(T("risk_model_performance").drop(columns="outcome"),
        "Performance of each predictor set and validation scheme (`risk_model_performance.tsv`).", digits=3,
        collapsed=True)
r.md(f"""**Absolute risks.** The predicted relative risks of the disease and of all-cause mortality enter a period
life table ({FITP} rates, 80+ open), which gives the risk of dying with the disease as certified cause over the rest
of life and over the next {pc['horizon']} years. Lifetime risk at age {pc['map_age']}, women: """
     + "; ".join(f"{plab[o]} {life(o, 2)}" for o in PO[:2]) + f". Men, {plab[PO[-1]]}: {life(PO[-1], 1)}." + """

**Reading.** The model predicts **certified** death: its map repeats the South / Southeast vs North / Northeast
gradient that the analyses above trace largely to diagnosis and registration. The predictors describe the
municipality, not the person, so everyone of the same age and sex in a municipality gets the same risk; and the
coefficients are collinear (e.g. the colour-or-race shares), not interpretable one by one.""")
nfig("risk_model_risks", f"Predicted lifetime and {pc['horizon']}-year risk by age and sex: municipalities at the "
                         "5th, 50th and 95th percentile of the predicted relative risk.")
nfig("risk_model_map", f"Predicted lifetime risk at age {pc['map_age']} per municipality (quintiles of each map).")

# -- In-hospital
hosp = T("admissions_hospital_outcomes")
hb = hosp[(hosp["scale"] == "period") & (hosp["area"] == "Brazil")].set_index(["outcome", "period"])
r.h3("SUS admissions: in-hospital outcomes")
r.md(f"""The SIH records what happened during the stay. Dementia admissions: in-hospital mortality
{arrow([hb.loc[('dementia', p), 'in_hospital_mortality_pct'] for p in ADM_P])}% ({' → '.join(ADM_P)}), mean stay
{arrow([hb.loc[('dementia', p), 'mean_days'] for p in ADM_P])} days; multiple sclerosis in-hospital mortality
{arrow([hb.loc[('multiple_sclerosis', p), 'in_hospital_mortality_pct'] for p in ADM_P])}% (infusion therapy
admissions).""")
hp = hosp[(hosp["scale"] == "period") & (hosp["area"] == "Brazil")][
    ["period", "label", "admissions", "in_hospital_mortality_pct", "mean_days", "icu_pct", "mean_cost"]]
r.table(hp, "In-hospital outcomes per period, Brazil (crude; cost in nominal BRL).", digits=3, collapsed=True)

# ---- Next steps ---------------------------------------------------------------------------------------------------
r.h2("Limitations and next steps")
r.md("""- **Ecological design.** Every association is between places, not people; municipal averages hide who is
  exposed and who dies.
- **Registration and access.** Dementia is under-recorded on death certificates and SUS admissions depend on access
  and on dependence on SUS; both follow the socioeconomic gradient. The robustness checks narrow, but do not close,
  the gap between ascertainment and risk.
- **Changing definitions.** Some 2022 variables come from different census tables than 2000 and 2010; the
  dictionary notes each difference.
- **Drug dispensing.** CEAF covers only SUS-dispensed drugs after a specialist protocol; a few state-months are
  missing on the DATASUS FTP each year, and a patient on two drugs counts twice.
- **Next analyses**: seasonality of the deaths (month of death) and further outcome groups (all causes, SINAN).""")

# ---- Appendix -----------------------------------------------------------------------------------------------------
outputs = [
    ("results/layer_<layer>.tsv, results/layer_<layer>_variables.tsv", "Exposome layers and their per-year statistics"),
    ("results/exposome_long.tsv", "Every exposome value: mun, year, variable, value"),
    ("results/exposome_dictionary.tsv, results/exposome_dictionary_years.tsv", "Variable dictionary"),
    ("results/population_pyramids.tsv, plots/population_pyramid_<year>.png", "Population pyramids"),
    ("plots/<set>_municipality_map.png, plots/altitude_municipality_map.png", "Municipal maps"),
    ("results/maps_data.xlsx", "Values and classes drawn on the maps"),
    ("results/maps_correlation_matrix.tsv, results/maps_correlation.tsv, results/maps_correlation.xlsx, "
     "plots/maps_correlation_<year>.png", "Correlations between the mapped variables"),
    ("results/maps_mfa_*.tsv, plots/maps_mfa_groups.png, plots/maps_mfa_scores_2d.png", "Multiple factor analysis"),
    ("results/pesticide_sources_comparison.tsv", "SISAGUA vs Censo Agropecuário"),
    (f"results/{NEURO}/outcome_*.tsv, admissions_summary.tsv, admissions_smr_quintiles.tsv",
     "Neurodegenerative outcomes: events, national rates, SMR / SAR quintiles (deaths, admissions_* for SIH)"),
    (f"results/{NEURO}/{{,admissions_}}asr_*, joinpoint_*, apc_*, smr_by_fifth*, smr_fifth_summary, smr_by_sex",
     "Age-standardised rates, joinpoint, age-period-cohort, fifths, sex"),
    (f"results/{NEURO}/{{,admissions_}}exwas_outcomes_change*.tsv, exwas_sex_heterogeneity.tsv",
     "Change ExWAS and its restricted, sex, control, non-linear, variance and mixture versions"),
    (f"results/{NEURO}/exwas_source_concordance*.tsv, exwas_negative_controls*.tsv", "Concordance and control outcomes"),
    (f"results/{NEURO}/admissions_hospital_outcomes.tsv", "In-hospital outcomes of the SUS admissions"),
    (f"results/{NEURO}/risk_model_*.tsv", "Person-level risk model: performance, calibration, coefficients, risks"),
    (f"plots/{NEURO}/*.png", "Outcome figures"),
]
r.appendix(outputs, env_files=sorted(inp.envs), config_files=[inp.config], session_file=inp.session)
r.write(sm.output[0])
tmpdir.cleanup()
