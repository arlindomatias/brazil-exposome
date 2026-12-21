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
        return "NA"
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
    """One bullet per column of a grid, 'label, years: median a → b → c unit', over the years with values; the P95 when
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
            parts.append(f"* {label(v)}, {ys}: median 0, P95 {values_unit([p for _, _, p in vals], unit)}")
        else:
            parts.append(f"* {label(v)}, {ys}: {values_unit([m for _, m, _ in vals], unit)}")
    return "\n".join(parts)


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
_sum = {k: tsv(os.path.join("results", NEURO, f"{k}.tsv")) for k in
        ("exwas_outcomes_change", "exwas_change_diagnosis_summary")}
_pov = _sum["exwas_outcomes_change"].query("exposure == 'poverty'").set_index("outcome")["rr"]
_trt = _sum["exwas_change_diagnosis_summary"].query("model == 'treatment'").set_index("outcome")["median_log_rr_ratio"]
r.h2("Summary")
r.md(f"""
* The atlas holds **{n_vars} variables in {n_layers} layers** for {n_mun:,} municipalities and {len(YEARS)} census years.
* **Dementia and Alzheimer deaths grew faster in poorer municipalities.** The RR per SD of poverty is {num(_pov['dementia'])} for dementia and {num(_pov['alzheimer'])} for Alzheimer.
* **Access to diagnosis explains part of this.** Adjusting for drug treatment shrinks the median log RR by {num(100 * (1 - _trt['alzheimer']), 2)}% for Alzheimer and {num(100 * (1 - _trt['dementia']), 2)}% for dementia.
""")
r.h2("Scope")
r.md(f"""This report describes how the **municipal exposome atlas of Brazil** is built from public data. It also shows the results so far.

The atlas is for researchers who relate where people live to health outcomes.
The outcomes come from DATASUS, the Brazilian public health information systems. The atlas has two parts:

1. **The exposome**
    * There is one table per layer, keyed on the municipality and the census year.
    * The tables form one long table and a variable dictionary.
    * Topics: climate, socioeconomic conditions, education, demography, health care, land use, air pollution and disasters.
    * A subset is mapped, correlated and summarised with a multiple factor analysis.
2. **Outcomes**, one group at a time. The first group is **neurodegenerative diseases**.
    * It covers dementia, Alzheimer disease, Parkinson disease and related outcomes.
    * Data: deaths from SIM and SUS hospital admissions from SIH.
    * Descriptive results: standardised ratios per municipality and period, trends, age-period-cohort models and socioeconomic gradients.
    * Exposome-wide association studies test their change over time, with a set of robustness checks.

One Snakemake workflow produces everything. The settings are in `config.yaml`.
The "Show code" button of each figure shows the code that drew it.""")
r.kpis([(f"{n_mun:,}", "municipalities"),
        (f"{n_layers}", "exposome layers"),
        (f"{n_vars}", "exposome variables"),
        (f"{n_values:,}", "municipal values"),
        (", ".join(map(str, YEARS)), "census years")])

# ---- Data -------------------------------------------------------------------------------------------------------
r.h2("Unit, key and reference years")
n_uf = regions["uf"].nunique()
r.md(f"""
| Item | Definition |
|---|---|
| Unit | **Municipality** in the current IBGE division: {n_mun:,} municipalities, {n_uf} states, 5 regions |
| Boundaries | IBGE mesh API |
| Key | **6-digit IBGE code**, the format used by DATASUS |
| Reference years | **Census years {', '.join(map(str, YEARS))}** |

**Sources without a value in a census year** contribute one of these:

* The mean of a window around it. For climate and PM2.5 it is ± {cfg['climate']['window']} years.
* The nearest edition. Censo Agropecuário 2006 stands for 2010 and 2017 stands for 2022.
  CNES uses July of 2010 and 2022.

Sources that start after 2000 leave 2000 empty. They are CNES, SISVAN, SINAN and fire hotspots.
They do not borrow a later year.

**Raw files stay outside the repository.** They are death records, satellite grids and census tables.
Only aggregated municipal tables are versioned. Only the build steps read the raw sources.""")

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
r.md(f"""Each layer is one table, with one row per municipality and census year and one column per variable.

| File | Content |
|---|---|
| `results/layer_<layer>.tsv` | The layer |
| `results/layer_<layer>_variables.tsv` | Its dictionary, with statistics per year |
| `results/exposome_long.tsv` | All layers stacked, {n_values:,} non-missing values |
| `results/exposome_dictionary.tsv` | Layer, domain, label, unit, years, municipalities per year, source and notes |

Of the {n_vars} variables:

* {tv.get('yes', 0)} change between census years.
* {tv.get('no', 0)} are time-invariant. They are geography and climate normals of 1991 to 2020.
* {tv.get('single year', 0)} exist in a single census year.""")
r.table(lay, "Exposome layers. Source: `results/exposome_dictionary.tsv`.")
r.table(dictionary[["variable", "layer", "domain", "label", "unit", "years"]
                   + [f"n_{y}" for y in YEARS]],
        "Variable dictionary: municipalities with a value per census year. Sources and notes per year are in "
        "`results/exposome_dictionary.tsv`.", collapsed=True)
r.md("""**Main sources:**

| Topic | Sources |
|---|---|
| Socioeconomic | Atlas of Human Development, 2000 and 2010; Census 2022 tables, SIDRA |
| Colour or race | Census colour-or-race tables |
| Vulnerability and deprivation | IPEA social vulnerability index; CIDACS deprivation index |
| Health care and nutrition | CNES, SIA, SI-PNI and SISVAN, from DATASUS |
| Land use | MapBiomas; Censo Agropecuário |
| Air | Satellite PM2.5, ACAG/WashU; NO2, Anenberg et al.; INPE fire hotspots |
| Pesticides | Censo Agropecuário; SINAN |
| Climate and altitude | BR-DWGD gridded weather data; WorldClim |
| Disasters | Atlas Digital de Desastres |

The README has one row per source, with the period, processing and caveats.""")

# Pesticide sources: why SISAGUA is not a layer
br = pest[pest["scope"] == "Brazil"].set_index("indicator")
r.h3("Drinking-water pesticides from SISAGUA: evaluated and not used")
monitored = br.loc["monitored", "mean"] if "monitored" in br.index else np.nan
r.md(f"""**SISAGUA is not used.** The pesticide layer uses only the Censo Agropecuário and the SINAN poisoning notifications.

SISAGUA has pesticide results of treated drinking water, 2020 to 2024. It was checked as a possible exposure:

* Only {100 * monitored:.0f}% of the municipalities were monitored.
* Most numeric "detections" are not reliable. They equal the laboratory limit, or nearly every pesticide
  of the sample was "quantified".
* The municipal detection rate does not follow farm pesticide use in the Censo Agropecuário 2017.
  See the Spearman values below.""")
r.table(br.reset_index()[["indicator", "municipalities", "median", "mean",
                          "spearman_pesticide_share", "spearman_pesticide_density"]],
        "SISAGUA indicators for Brazil. Spearman correlations are with the share of farm establishments that used "
        "pesticides and with their density. Both come from the Censo Agropecuário 2017.", digits=3, collapsed=True)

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
r.md(f"""**Brazil aged quickly** between {YEARS[0]} and {last}.

| Share of the population | {' → '.join(map(str, YEARS))} |
|---|---|
| Under 15 | {arrow(under15)}% |
| Aged 65+ | {arrow(over65)}% |

* The youngest region in {last} was the {reg_u15.idxmax()}: {num(reg_u15.max())}% under 15 and {num(reg_o65[reg_u15.idxmax()])}% aged 65+.
* The oldest was the {reg_o65.idxmax()}: {num(reg_o65.max())}% aged 65+.

**Source.** Denominators are the DATASUS **POPSVS** estimates, from the Ministry of Health and IBGE.
They give population by municipality, sex and single year of age for 2000 to 2024. The last age is 80+, open.
The repository keeps 5-year age groups.

**Figures.** Bars are shares of the total population of each area. Areas of different size compare by shape.
In the region panels, the grey outline is the pyramid of Brazil in the same year.""")
for y in YEARS:
    figure(f"plots/population_pyramid_{y}.png",
           f"Population by sex and 5-year age group, Brazil and regions, {y}. Source: POPSVS.",
           code=["population_pyramid"])

# ---- Maps ---------------------------------------------------------------------------------------------------------
r.h2("Maps of the exposome")
r.md(f"""Each theme has one set of municipal maps, with one row per census year.
The **mapped variables are also the analysis set**. The correlations, the multiple factor analysis and the outcome models use them.

* **Classes:** most columns use **quintile classes**. The cut points are pooled over the rows.
  The same colour means the same range in every year.
* **Zero class:** it is added when many municipalities have no value above zero, as for hospital beds or mining.
* **PM2.5 and climate:** they use a continuous diverging scale.
  The white point is the population-weighted mean of Brazil.
* **Panels:** each one prints the value and range of Brazil for its year.
* **Values:** `results/maps_data.xlsx` has one sheet per census year, with the class of each municipality.
* **Medians quoted below** are municipal medians from the layer dictionaries. Each municipality counts once.""")

alt_med, alt_p5, alt_p95 = (stat("altitude_mean", YEARS[0], c) for c in ("median", "p5", "p95"))
r.h3("Altitude")
r.md(f"""The municipal median is **{num(alt_med)} m**. P5 is {num(alt_p5)} m and P95 is {num(alt_p95)} m.

* The value is the mean of the WorldClim 2.1 cells inside the polygon. Cells have 30 arc-seconds.
* Classes are fixed, in `maps.altitude_breaks`.""")
figure("plots/altitude_municipality_map.png", "Mean altitude per municipality. Source: WorldClim 2.1, SRTM-derived.")

GRID_TEXT = {
    "climate": "Climate of each census-year window, from the BR-DWGD gridded data at 0.1°. Values are area-weighted "
               "means over the municipality. Each column has one colour scale shared by the three periods.",
    "socioeconomic": "Income, poverty and sanitation.\n\n"
                     "* 2000 and 2010 come from the Atlas of Human Development, based on census microdata.\n"
                     "* 2022 comes from the Census 2022 tables.\n"
                     "* Income is in R$ of August 2010 in every year.\n"
                     "* Garbage collection covers urban households in the Atlas and all households in 2022. "
                     "Part of its 2022 fall is definition.\n"
                     "* Inadequate water and sewage has no 2022 equivalent.",
    "education": "Illiteracy is for ages 15+. Completed primary and higher education are for ages 25+.",
    "demography": "Ageing, population density, formal work, urban population and the predominant colour or race.\n\n"
                  "* Density uses the official IBGE area.\n"
                  "* Urban population has 2000 and 2010 only.\n"
                  "* Formal work in 2022 is the share of workers contributing to social security. "
                  "This is a slightly different definition.",
    "health": "Health care and nutrition around 2010 and 2022. CNES, SISVAN and SIA have no data around 2000.\n\n"
              "* Infant vaccination coverage has 2010 only.\n"
              "* Adult obesity is among SISVAN users.\n"
              "* SUS Pap smears and mammograms are per woman of the target age.\n"
              "* SISVAN coverage grew from about 6% to 17% of adults. "
              "Part of the rise in obesity is a broader sample.",
    "health_access": "Doctors per 1,000 inhabitants and the great-circle distance to the nearest municipality with "
                     "ICU beds, a CT scanner or an oncology centre. Source: CNES, July of the census year.",
    "land_use": "MapBiomas Collection 11 land cover of the census year, as % of the municipal area.",
    "air": "Satellite PM2.5, surface NO2, fire hotspots and confirmed pesticide poisonings from SINAN.",
}
for grid in grids:
    g = grids[grid]
    r.h3(g["title"].split(" by municipality")[0])
    r.md(f"""{GRID_TEXT.get(grid, '')}

**Municipal medians:**

{median_line(grid)}""")
    figure(f"plots/{grid}_municipality_map.png", g["title"] + ". " + " ".join(str(g.get("note", "")).split()).replace(" · ", ". "),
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
            f"{label.replace('-', ' to ')}, mean of the {' and '.join(map(str, ys))} censuses")


cs["year"] = cs["year"].astype(str)
cs = cs.set_index("year").loc[list(CORR_P)].reset_index().rename(columns={"year": "period"})
y_mid = list(CORR_P)[0]
c_mid = cs.set_index("period").loc[y_mid]
r.md(f"""**Strong correlations are often not significant once spatial structure is accounted for.** Many follow the same north-south gradient.

| {y_mid.replace('-', ' to ')} | Value |
|---|---|
| Pairs | {int(c_mid['pairs'])} |
| Pairs with absolute ρ > 0.7 | {int(c_mid['strong'])} |
| Spatially significant pairs | {int(c_mid['significant'])} |
| Median n<sub>eff</sub>, instead of ~5,570 | {num(c_mid['median_n_eff'])} |

**Periods.** There is one matrix per period of the outcome analyses, not one per census year:

* The initial exposome: {corr_period(list(CORR_P)[0])}. Every ExWAS uses this one.
* The final exposome: {corr_period(list(CORR_P)[-1])}.

**Test.** The values are Spearman correlations over pairwise complete municipalities.

* Neighbouring municipalities are alike. A naive test treats them as independent and calls almost every correlation significant.
* **Dutilleul's modified t test** uses an effective sample size, n<sub>eff</sub>.
  It comes from the spatial autocorrelation of both variables: Moran's I of the ranks in distance classes.
* Benjamini-Hochberg then runs over the pairs of the period.
* In the figures, bold = spatial q < {cfg['exposome']['alpha']}.
  An asterisk = significant with at least a {marked_effects[0]} effect, |ρ| ≥ 0.1.""")
r.table(cs, "Correlations per period. Strong = |ρ| > 0.7. Significant "
            "= spatial q < 0.05. Marked = significant with |ρ| ≥ 0.1. Source: `results/maps_correlation.tsv`.", digits=3)
top = (corr[corr["marked"]].assign(abs_rho=lambda d: d["rho"].abs())
       .sort_values(["year", "abs_rho"], ascending=[True, False]).groupby("year").head(5))
r.table(top.rename(columns={"year": "period"})[["period", "label1", "label2", "rho", "n_eff", "q_spatial"]],
        "The five strongest spatially significant correlations of each period.", digits=3)
for y in CORR_P:
    figure(f"plots/maps_correlation_{y}.png",
           f"Spearman correlations between the mapped variables, {corr_period(y)}. Brackets group the variables by "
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
    return ", ".join(f"{lc(label(v))} {l:+.2f}"
                     for v, l in zip(d["variable"], d["loading"]))


gb = (mfa_groups[(mfa_groups["year"] == y_mid) & (mfa_groups["analysis"] == "total")
                 & (mfa_groups["component"] == 1)][["group", "between_share_pct"]]
      .sort_values("between_share_pct", ascending=False))
r.md(f"""The analysis shows how municipalities and states separate or come closer across the census years.

* **Between states** carries {arrow(between['inertia_share_pct'].reindex(YEARS))}% of the total inertia, in {', '.join(map(str, YEARS))}.
    * By map set in {y_mid}: {', '.join(f"{g} {num(s)}%" for g, s in zip(gb['group'], gb['between_share_pct']))}.
* **Total dimension 1** is a socioeconomic gradient. It holds {arrow(tot1['variance_pct'].reindex(YEARS))}% of the variance.
    * Strongest loadings in {y_mid}: {top_loadings(y_mid, 'total')}.
* **Within states, dimension 1** is an urban-rural axis. It holds {arrow(win1['variance_pct'].reindex(YEARS))}% of the variance.
    * Strongest loadings in {y_mid}: {top_loadings(y_mid, 'within')}.

**Method**, a **multiple factor analysis** or MFA for each census year:

* Each map set is a group. Its variables are weighted by 1 / the first eigenvalue of the PCA of the group.
  A set with many redundant variables does not dominate.
* Variables enter as weighted ranks. Municipalities are weighted by the {mf['weights'][mf['weight']].lower()}.
* Missing values are imputed iteratively. They are at most {num(mfa_eig['imputed_pct'].max())}%.
* **Between states:** each municipality is replaced by the mean of its state.
* **Within states:** the deviation from that mean.""")
figure("plots/maps_mfa_groups.png",
       "MFA group summary per census year: contribution of each map set to the first dimensions, share of the "
       "inertia of each set that lies between states, and RV coefficients between sets. ↙ total, ↗ within states.")
figure("plots/maps_mfa_scores_2d.png",
       "MFA scores on dimensions 1 and 2. Rows = census years. Columns = total, between states and within "
       "states. Between states has one point per state. Colours = regions.")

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
r.md(f"""Two DATASUS systems give the outcomes, both by municipality of residence:

| | Deaths | SUS hospital admissions |
|---|---|---|
| System | Mortality Information System, SIM | Hospital Information System, SIH |
| Period | 1996 to 2024 | {adm['change']['annual'][0]} to 2024 |
| Case definition | Underlying cause, or any line of the certificate | AIH type 1, main diagnosis or any diagnosis |

* **Every analysis runs identically on both.** A finding seen in two independent registration systems
  can be told from an artefact of one.
* **Admissions cover only SUS-financed care.** They mix disease, access to hospitals and dependence on SUS.
* **The list also holds** mixed dementia categories and three non-degenerative comparators.
  They are multiple sclerosis, epilepsy and stroke. Each has a category tag.""")
r.table(odef[["outcome", "label", "category", "codes", "admissions"]],
        "Outcome definitions. Deaths are by underlying cause unless stated. Admissions are by main diagnosis. "
        "Source: `results/neurodegenerative_diseases/outcome_definitions.tsv`.")

# -- SMR / SAR maps
r.h3("Standardised ratios and maps")
r.md(f"""Age is the main risk factor. Each municipality is therefore compared with its **expected** events.
Expected events come from the national sex × 5-year-age rates of the same period, applied to its population.

* **SMR**, the standardised mortality ratio, is observed / expected for deaths.
* **SAR**, the standardised admission ratio, is the same for admissions.
* 1 = the national level of that period.
* **Maps show empirical Bayes ratios**, Poisson-gamma with a national prior. Small municipalities have few expected events.
* **Periods** are those of the change analyses. Deaths: {' and '.join(DTH_P)}. Admissions: {' and '.join(ADM_P)}.
  The last one stops before the COVID-19 surge.""")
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
r.md(f"""**Dementia deaths show a steep north-south gradient that narrows.** Admissions follow the same geography.

| Region | SMR, {' → '.join(DTH_P)} | SAR, {' → '.join(ADM_P)} |
|---|---|---|
| North | {arrow(dd['smr_north'].reindex(DTH_P))} | See the table above |
| Northeast | {arrow(dd['smr_northeast'].reindex(DTH_P))} | {arrow(da['sar_northeast'].reindex(ADM_P))} |
| South | {arrow(dd['smr_south'].reindex(DTH_P))} | {arrow(da['sar_south'].reindex(ADM_P))} |

**Inference:** "richer = higher" is the opposite of the known epidemiology of dementia.

* Low ratios in the North and Northeast mostly reflect diagnosis, certification and access.
* The catch-up over time reflects better registration.""")
for stem in cfg["outcomes"]["smr_maps"]:
    nfig(stem, "Empirical Bayes SMR of deaths in quintiles. Rows = periods and columns = outcomes. Cut points are per "
               "outcome × period. Grey = no variation to rank, with prior variance ~0.")
    nfig("admissions_" + stem.replace("outcome_", ""), "The same for SUS admissions, SAR.")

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
r.md(f"""**Death certificates, not hospital care, carry most of the rise.** Admissions grow much less than deaths.

The table shows the average annual percent change, AAPC, for Brazil:

| Series | AAPC, deaths | AAPC, admissions |
|---|---|---|
| Dementia | {num(ab.loc['dementia', 'aapc_deaths'])}% | {num(ab.loc['dementia', 'aapc_admissions'])}% |
| Alzheimer | {num(ab.loc['alzheimer', 'aapc_deaths'])}% | {num(ab.loc['alzheimer', 'aapc_admissions'])}% |
| Parkinson | {num(ab.loc['parkinson', 'aapc_deaths'])}% | See the table below |
| Ill-defined causes | {num(ab.loc['ill_defined', 'aapc_deaths'])}% | Not applicable |

* The dementia death rate went from {num(asr_dem.loc[y0, 'asr'])} per 100,000 in {y0} to {num(asr_dem.loc[y1, 'asr'])} in {y1}.
  Joinpoints: {ab.loc['dementia', 'joinpoints_deaths']}.
* The rise is fastest where registration was poorest. Dementia AAPC: {', '.join(f'{k} {num(v)}%' for k, v in reg_aapc.items())}.

**Method:**

* Yearly rates are standardised to the Segi world standard, for Brazil, the regions and each sex.
* Joinpoint regression fits log-linear segments. BIC chooses up to {outcomes['joinpoint']['max_joinpoints']} joinpoints.
* Reference series are ill-defined causes and all causes.""")
r.table(aapc_table(), "AAPC of the age-standardised rates, in %, Brazil. Deaths have the 95% CI. SUS admissions are alongside.",
        digits=2, collapsed=True)
nfig("asr_joinpoint", "Age-standardised death rates and joinpoint fits, Brazil and regions.")
nfig("joinpoint_aapc", "AAPC of the death rates by area and sex.")
nfig("admissions_asr_joinpoint", "Age-standardised SUS admission rates and joinpoint fits.")

# -- APC
r.h3("Age-period-cohort")
apc = T("apc_summary")
ad = apc[(apc["area"] == "Brazil") & (apc["sex"] == "all")].set_index("series")
ld = T("apc_local_drifts")
ldd = ld[(ld["series"] == "dementia") & (ld["area"] == "Brazil") & (ld["sex"] == "all")]
r.md(f"""| Death rates | Net drift per year |
|---|---|
| Dementia | {num(ad.loc['dementia', 'net_drift'])}% |
| Alzheimer | {num(ad.loc['alzheimer', 'net_drift'])}% |
| Parkinson | {num(ad.loc['parkinson', 'net_drift'])}% |
| Ill-defined causes | {num(ad.loc['ill_defined', 'net_drift'])}% |

* **The local drift of dementia rises with age.** It goes from {num(ldd['local_drift'].iloc[0])}% at {ldd['age_group'].iloc[0]} to {num(ldd['local_drift'].iloc[-1])}% at {ldd['age_group'].iloc[-1]}.
* **Inference:** this is a period effect concentrated in the oldest. It is the signature of certification catching up.
  It does not suggest younger cohorts carrying more risk.

**Data and model.** POPSVS stops at 80+. The model therefore uses other inputs:

* IBGE population projections by state, up to 90+.
* SIM deaths re-read by state, ages {apc['ages'].iloc[0]}, in 5-year periods and cohorts.
* Estimable functions: net drift, local drifts, period RR and cohort RR.""")
nfig("apc_effects", "Age-period-cohort effects of the death rates: age curve, period and cohort RR, local drifts.")
nfig("admissions_apc_effects", "The same for SUS admissions.")

# -- fifths
r.h3("Socioeconomic gradient: ratio by income and illiteracy fifth")
f5 = T("smr_fifth_summary")
f5a = T("admissions_smr_fifth_summary")
fb = f5[(f5["area"] == "Brazil") & (f5["variable"] == "income_per_capita")].set_index(["outcome", "period"])
fa = f5a[(f5a["area"] == "Brazil") & (f5a["variable"] == "income_per_capita")].set_index(["outcome", "period"])
within = f5[(f5["outcome"] == "dementia") & (f5["variable"] == "income_per_capita") & (f5["period"] == DTH_P[-1])
            & f5["area"].isin(["South", "Southeast"])].set_index("area")["ratio_top_bottom"]
r.md(f"""The table compares the richest and the poorest income fifth, for dementia.

| Measure | Periods | Value |
|---|---|---|
| SMR ratio, richest / poorest | {' → '.join(DTH_P)} | {arrow([fb.loc[('dementia', p), 'ratio_top_bottom'] for p in DTH_P])} |
| Ill-defined causes among deaths, poorest fifth | {' → '.join(DTH_P)} | {arrow([fb.loc[('dementia', p), 'ill_defined_bottom'] for p in DTH_P])}% |
| SAR ratio, richest / poorest | {' → '.join(ADM_P)} | {arrow([fa.loc[('dementia', p), 'ratio_top_bottom'] for p in ADM_P])} |

* **The gradient persists within regions.** SMR ratio in {DTH_P[-1]}: {', '.join(f'{k} {num(v)}' for k, v in within.items())}.
* Fifths are population-weighted. They use income per capita and illiteracy, over Brazil and within each region.
* The values come from the census year at or before the start of each period.""")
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
r.md(f"""**Exposures whose association differs between sexes:**

* Deaths: {int(het['heterogeneous'].sum())}. Outcomes: {', '.join(sorted(set(het.loc[het['heterogeneous'], 'outcome'].map(labels)))) or 'none'}.
* Admissions: {int(heta['heterogeneous'].sum())}.

Observed / expected and the change ExWAS were refitted within each sex, with the national rates of that sex.
A z test compares the log RRs, with Benjamini-Hochberg.

**Female / male age-standardised death rate ratio**, first → last year:

| Outcome | Ratio |
|---|---|
| Dementia | {arrow(fm['dementia'])} |
| Alzheimer | {arrow(fm['alzheimer'])} |
| Parkinson | {arrow(fm['parkinson'])} |""")
nfig("exwas_sex_comparison", "Change ExWAS RR in women vs men, deaths. Outlined = heterogeneous.")

# -- Change ExWAS
r.h3("Change ExWAS")
yr = str(outcomes["exwas"]["exposome_years"][0])
r.md(f"""An exposome-wide association study, or ExWAS, of the **change** of each outcome asks one question.
Does the exposome predict where the ratio grew or fell?

| Item | Definition |
|---|---|
| Exposome | **Mean of the 2000 and 2010 censuses** per municipality. Variables with one census year keep it |
| Exposures | The mapped variables, z-scored. Very skewed ones are logged first |
| Change, deaths | {dp1[0]} to {dp1[1]} vs {dp2[0]} to {dp2[1]} |
| Change, admissions | {ap1[0]} to {ap1[1]} vs {ap2[0]} to {ap2[1]} |
| Model | Binomial: events of the second period out of both, offset log(E₂ / E₁) |
| Registration adjuster, deaths | Change in % ill-defined causes of all deaths |
| Registration adjuster, admissions | Change in all-cause SUS admission O/E |
| State | Fixed effects, with standard errors clustered by state |
| RR | Ratio of the final / initial ratio, per SD of the exposure |
| Marked | Benjamini-Hochberg q < {alpha} within outcome, and RR ≥ {mark} or ≤ 1/{mark} |""")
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
    f = lambda t: ", ".join(f"{lc(l)} {num(v)}" for l, v in zip(t["label"], t["rr"]))
    parts = ([f"    * Higher with: {f(up)}."] if len(up) else []) + ([f"    * Lower with: {f(down)}."] if len(down) else [])
    return "\n".join(parts) if parts else "    * None marked."


r.md(f"""**Dementia and Alzheimer grow faster in poorer municipalities.** Numbers are the RR of the strongest marked exposures.

* **Deaths, dementia**
{ex_text(exd, 'dementia')}
* **Deaths, Alzheimer**
{ex_text(exd, 'alzheimer')}
* **Admissions, dementia**
{ex_text(exa, 'dementia')}

Marked exposures for deaths: {int(cn.loc['parkinson', 'marked_deaths'])} for Parkinson disease and {int(cn.loc['multiple_sclerosis', 'marked_deaths'])} for multiple sclerosis.""")
nfig("exwas_outcomes_change", "Change ExWAS of the deaths: RR per SD of each mapped variable. \\* = marked. Columns are "
                              "grouped by outcome category.")
nfig("admissions_exwas_outcomes_change", "Change ExWAS of the SUS admissions.")

# -- Robustness
r.h3("Is the socioeconomic axis only registration?")
r.md("""Diagnosis and certification may be catching up in poorer places. That alone could create the socioeconomic associations.
Six checks test this. Each one runs on deaths and admissions.""")
rs10 = T("exwas_outcomes_change_restricted_10")
rs5 = T("exwas_outcomes_change_restricted_5")
pv = {k: t[(t["outcome"] == o) & (t["exposure"] == "poverty")]["rr"].iloc[0]
      for k, t in (("all", exd), ("10", rs10), ("5", rs5)) for o in ["dementia"]}
pva = {k: t[(t["outcome"] == "alzheimer") & (t["exposure"] == "poverty")]["rr"].iloc[0]
       for k, t in (("all", exd), ("10", rs10), ("5", rs5))}
nmun = {k: int(t[t["outcome"] == "dementia"]["n"].median()) for k, t in (("10", rs10), ("5", rs5))}
lim = outcomes["exwas"]["restrict_ill_defined"]
r.md(f"""**1. Well-registered municipalities only.** The axis does not weaken where registration was already good.

| Municipalities | With dementia deaths | Poverty RR, dementia | Poverty RR, Alzheimer |
|---|---|---|---|
| All | See the ExWAS above | {num(pv['all'])} | {num(pva['all'])} |
| < {lim[0]}% ill-defined | {nmun['10']:,} | {num(pv['10'])} | {num(pva['10'])} |
| < {lim[1]}% ill-defined | {nmun['5']:,} | {num(pv['5'])} | {num(pva['5'])} |

The percentages are ill-defined causes among all deaths in the initial period. RRs are for deaths.""")
nfig("exwas_outcomes_change_restricted_10", f"Change ExWAS of the deaths, municipalities with < {lim[0]}% ill-defined "
                                            "deaths in the initial period.", "exwas_outcomes_change")
conc = T("exwas_source_concordance")
exlab = dict(zip(exd["exposure"], exd["label"]))


def rep_labels(text):
    """'poverty 1.51/2.59; ...' -> 'poverty 1.51 / 2.59, ...' with labels."""
    out = []
    for part in str(text).split("; "):
        e, v = part.rsplit(" ", 1)
        a, b = v.split("/")
        out.append(f"{lc(exlab.get(e, e))} {a} / {b}")
    return ", ".join(out)

cc = conc[conc["version"] == "all"].set_index("outcome")
cc10 = conc[conc["version"] == f"restricted_{lim[0]}"].set_index("outcome")
r.md(f"""**2. Deaths vs admissions.** Two independent systems agree for dementia and Alzheimer, but not for the other outcomes.

| Outcome | Correlation of the log RRs, all | Well-registered municipalities |
|---|---|---|
| Dementia | {num(cc.loc['dementia', 'corr_log_rr'])} | {num(cc10.loc['dementia', 'corr_log_rr'])} |
| Alzheimer | {num(cc.loc['alzheimer', 'corr_log_rr'])} | {num(cc10.loc['alzheimer', 'corr_log_rr'])} |
| Parkinson | {num(cc.loc['parkinson', 'corr_log_rr'])} | Not shown |
| Multiple sclerosis | {num(cc.loc['multiple_sclerosis', 'corr_log_rr'])} | Not shown |
| Stroke | {num(cc.loc['stroke', 'corr_log_rr'])} | Not shown |

* Alzheimer exposures marked in both, in the same direction, with RR deaths / admissions: {rep_labels(cc.loc['alzheimer', 'replicated_exposures'])}.
* None is marked in opposite directions.""")
nfig("exwas_source_concordance", "Change ExWAS RR of each exposure, deaths vs SUS admissions, one panel per outcome.")
nc = T("exwas_negative_controls")
ncr = T("exwas_negative_controls_rr")
pov = ncr[(ncr["exposure"] == "poverty") & (ncr["source"] == "deaths")].set_index("outcome")["rr"]
ncd = nc[(nc["source"] == "deaths") & (nc["case"] == "dementia")]
r.md(f"""**3. Control outcomes.** Part of the gradient is a general convergence of poorer municipalities. Most of it is specific to dementia.

| Outcome, deaths | Poverty RR |
|---|---|
| Dementia | {num(pov['dementia'])} |
| Alzheimer | {num(pov['alzheimer'])} |
| All causes | {num(pov['all_causes'])} |
| Ischaemic heart disease | {num(pov['ischaemic_heart'])} |
| Cancer | {num(pov['cancer'])} |
| External causes | {num(pov['injuries'])} |

* The same model was fitted for outcomes outside the neurological set, at ages 60+, and for stroke.
  Defined causes are also in the set.
* The controls share the direction but not the strength.
  Their correlation with dementia is {num(ncd['corr_log_rr'].min())} to {num(ncd['corr_log_rr'].max())}.""")
nfig("exwas_negative_controls", "Dementia and Alzheimer change ExWAS next to the control outcomes.")
mx = T("exwas_outcomes_change_mixtures")
mxa = T("admissions_exwas_outcomes_change_mixtures")
mxc = T("exwas_outcomes_change_mixtures_controls")
ps_ = lambda t, o, s: t[(t["outcome"] == o) & (t["set"] == s)]["psi_rr"].iloc[0]
r.md(f"""**4. Mixtures.** Socioeconomic deprivation holds as a block. Psi = RR when the whole set rises one quartile.

| Outcome | Psi, deaths | Psi, admissions |
|---|---|---|
| Dementia | {num(ps_(mx, 'dementia', 'socioeconomic'))} | {num(ps_(mxa, 'dementia', 'socioeconomic'))} |
| Alzheimer | {num(ps_(mx, 'alzheimer', 'socioeconomic'))} | {num(ps_(mxa, 'alzheimer', 'socioeconomic'))} |
| Parkinson | {num(ps_(mx, 'parkinson', 'socioeconomic'))} | Not shown |
| Control outcomes | {num(mxc[mxc['set'] == 'socioeconomic']['psi_rr'].min())} to {num(mxc[mxc['set'] == 'socioeconomic']['psi_rr'].max())} | Not shown |

* The method is quantile g-computation. Each set enters one change model in quartiles.
* The sets are socioeconomic, health-care supply, environment and the whole exposome.
* Members are oriented so that higher = more deprivation or less supply.
* The whole-exposome mixture is unstable. Its strongly correlated members cancel.""")
nfig("exwas_mixtures", "Quantile g-computation: psi per set and outcome, for deaths and admissions, and the weights of "
                       "the socioeconomic set.")
nl = T("exwas_outcomes_change_nonlinear")
cv = T("exwas_outcomes_change_nonlinear_curves")
c = cv[(cv["outcome"] == "dementia") & (cv["exposure"] == "poverty")].set_index(["model", "percentile"])["rr"]
r.md(f"""**5. Shape.** The socioeconomic curves rise up to about the 75th percentile and then flatten.
The linear ExWAS therefore overstates the poorest extreme.

| Poverty, dementia RR vs the median municipality | Spline | Linear |
|---|---|---|
| P1 | {num(c[('spline', 1.0)])} | Not shown |
| P75 | {num(c[('spline', 75.0)])} | Not shown |
| P99 | {num(c[('spline', 99.0)])} | {num(c[('linear', 99.0)])} |

* Each exposure was fitted with a natural cubic spline of 4 df and with a line.
  The comparison uses a quasi-likelihood F test and ΔQAIC.
* With ~5,000 municipalities, most exposures of the frequent outcomes test non-linear.
  For dementia they are {int(nl[nl['outcome'] == 'dementia']['nonlinear'].sum())} of {int((nl['outcome'] == 'dementia').sum())}.""")
nfig("exwas_outcomes_change_nonlinear", "Exposure-response curves of the change, deaths: spline with 95% CI and "
                                        "linear fit.", "exwas_change_nonlinear")
va = T("exwas_outcomes_change_variance")
vaa = T("admissions_exwas_outcomes_change_variance")
vv = lambda t, o, s, sch="random": t[(t["outcome"] == o) & (t["set"] == s) & (t["scheme"] == sch)
                                     & t["added_to"].isna()]["r2"].iloc[0]
r.md(f"""**6. Variance explained.** The exposome captures the same geography as state and registration. It adds little beyond them.

| Dementia, predictors | R² |
|---|---|
| Deaths: state + registration adjuster | {num(vv(va, 'dementia', 'State + adjuster'))} |
| Deaths: exposome | {num(vv(va, 'dementia', 'Exposome'))} |
| Deaths: everything | {num(vv(va, 'dementia', 'Exposome + state + adjuster'))} |
| Deaths: exposome in unseen states, leave one state out | {num(vv(va, 'dementia', 'Exposome', 'leave_one_state_out'))} |
| Admissions: everything | {num(vv(vaa, 'dementia', 'Exposome + state + adjuster'))} |

R² is the share of the extra-binomial variance of the change that is explained.
It is beta-binomial, 1 − ρ(set) / ρ(null), with 10-fold cross-validation.""")
nfig("exwas_outcomes_change_variance", "Cross-validated variance of the change explained by predictor set, deaths.",
     "exwas_change_variance")
r.md("""**Reading.** The socioeconomic axis of dementia and Alzheimer passes these checks:

* It survives good registration.
* It replicates in an independent system.
* It is 2 to 4 times stronger than in other causes of old-age death.
* It holds as a block.

**Other explanations remain possible.** These data cannot separate them from risk:

* Diagnosis and certification of dementia in particular, rather than ill-defined causes in general.
* Competing mortality.""")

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
r.md(f"""Poorer municipalities may have fewer dementia deaths only because dementia is diagnosed and certified less there.
An indicator of **diagnosed** disease, independent of the death certificate, should then show the same deficit.
Two sources were added.

**Drug dispensing, CEAF.** In {CP[-1]} treatment has the **same income gradient as the deaths**, only steeper.

| Alzheimer, {CP[-1]} | Poorest fifth | Richest fifth |
|---|---|---|
| Treatment O/E | {num(cf.loc[(CP[-1], 'alzheimer', 1), 'ceaf'])} | {num(cf.loc[(CP[-1], 'alzheimer', 5), 'ceaf'])} |
| Deaths O/E | {num(cf.loc[(CP[-1], 'alzheimer', 1), 'deaths'])} | {num(cf.loc[(CP[-1], 'alzheimer', 5), 'deaths'])} |
| Deaths per treated person | {num(cf.loc[(CP[-1], 'alzheimer', 1), 'deaths_per_treated'])} | {num(cf.loc[(CP[-1], 'alzheimer', 5), 'deaths_per_treated'])} |

**Across municipalities, treatment follows the death ratio much more than the admission ratio.**

| Spearman with the treatment ratio | Deaths | Admissions |
|---|---|---|
| Alzheimer | {num(cco.loc[(CP[-1], 'alzheimer'), 'rho_ceaf_deaths'])} | {num(cco.loc[(CP[-1], 'alzheimer'), 'rho_ceaf_admissions'])} |
| Dementia | {num(cco.loc[(CP[-1], 'dementia'), 'rho_ceaf_deaths'])} | {num(cco.loc[(CP[-1], 'dementia'), 'rho_ceaf_admissions'])} |

**About the source:**

* CEAF is the Specialised Component of Pharmaceutical Assistance. It dispenses drugs free of charge after a specialist diagnosis.
* The drugs are anti-dementia, anti-parkinsonian and for multiple sclerosis.
* Data: SIA APAC-medication files, {int(cr.index.get_level_values('year').min())} to {int(cr.index.get_level_values('year').max())}.
* Unit: treated person-years, which are patient-drug-months / 12.
* They are standardised like the deaths, as O/E from the national sex × age rates, in {' and '.join(CP)}.
  Ages are {dg['ceaf_outcomes']['alzheimer']}+ for the dementias and Parkinson.
* Alzheimer treatment peaked in {int(alz.idxmax())}, at {num(alz.max())} per 100,000 aged {dg['ceaf_outcomes']['alzheimer']}+. It fell to {num(alz.iloc[-1])} in {int(alz.index[-1])}.
  The number treated is flat while the older population grows.""")
nfig("ceaf_treatment", f"CEAF treated person-years per 100,000, Brazil and regions, and observed / expected by "
                       f"income fifth in {CP[-1]}: treatment, deaths and SUS admissions.")
r.table(T("ceaf_fifths"), "O/E by income fifth of CEAF treatment, deaths and SUS "
        "admissions, and deaths per treated person. 1 = poorest, census 2010. Source: `ceaf_fifths.tsv`.", digits=3, collapsed=True)
r.md(f"""**Death certificates.** The values are for deaths with Alzheimer disease as underlying cause in {CP[-1]}.

* Deaths at home: {num(cfi.loc[(CP[-1], 'alzheimer', 1), 'home'])}% in the poorest income fifth and {num(cfi.loc[(CP[-1], 'alzheimer', 5), 'home'])}% in the richest.
* Most frequent immediate causes, on line A: {', '.join(f"{c} {num(p_)}%" for c, p_ in zip(cl['code'], cl['pct']))}.
* The tables hold place of death, medical assistance, autopsy and certifier by municipality.
  They also hold the codes written on each certificate line.""")
nfig("certificate_indicators", "Death-certificate indicators per year: place of death, medical assistance, autopsy "
                               "and certifier, by cause group.")
r.md(f"""**Change ExWAS adjusted for diagnosis.** Adjusting for treatment shrinks the associations. Certificate covariates barely move them.

| Deaths | Alzheimer | Dementia |
|---|---|---|
| Median log RR left after adjusting for treatment | {num(100 * ds.loc[('alzheimer', 'treatment'), 'median_log_rr_ratio'])}% | {num(100 * ds.loc[('dementia', 'treatment'), 'median_log_rr_ratio'])}% |
| Poverty RR, base → treatment | {num(ds.loc[('alzheimer', 'base'), 'poverty_rr'])} → {num(ds.loc[('alzheimer', 'treatment'), 'poverty_rr'])} | {num(ds.loc[('dementia', 'base'), 'poverty_rr'])} → {num(ds.loc[('dementia', 'treatment'), 'poverty_rr'])} |
| Marked exposures, base → treatment | {int(ds.loc[('alzheimer', 'base'), 'marked'])} → {int(ds.loc[('alzheimer', 'treatment'), 'marked'])} | {int(ds.loc[('dementia', 'base'), 'marked'])} → {int(ds.loc[('dementia', 'treatment'), 'marked'])} |
| RR per SD of the initial treatment ratio | {num(dc.loc[('alzheimer', 'treatment', 'ceaf_initial'), 'rr'])} | {num(dc.loc[('dementia', 'treatment', 'ceaf_initial'), 'rr'])} |

* **Certificate model:** Alzheimer marked exposures go from {int(ds.loc[('alzheimer', 'base'), 'marked'])} to {int(ds.loc[('alzheimer', 'certificate'), 'marked'])}.
* **Covariates:** the certificate model adds the change in hospital deaths and in medically assisted deaths.
  The treatment model adds the CEAF treatment ratio of both periods. A third model has both.
* **Initial treatment:** municipalities with more treated patients in {CP[0]} had a smaller later rise in deaths.
  Where diagnosis was already in place, there was less to catch up.

**Reading.** Diagnosed-and-treated disease is distributed like certified deaths.

* **Inference:** a good part of the socioeconomic gradient is access to diagnosis.
* It accounts for {num(100 * (1 - ds.loc[('alzheimer', 'treatment'), 'median_log_rr_ratio']), 2)}% of the change associations for Alzheimer and {num(100 * (1 - ds.loc[('dementia', 'treatment'), 'median_log_rr_ratio']), 2)}% for dementia, by median log RR.
  It does not account for all of them.""")
nfig("exwas_change_diagnosis", "Change ExWAS of the deaths, largest marked associations. Base model and the "
                               "models adjusted for certificate and CEAF treatment covariates.")

# -- Person-level risk model
pc = outcomes["prediction"]
PO = list(pc["outcomes"])
FITP, TRNP = " to ".join(map(str, pc["fit_period"])), " to ".join(map(str, pc["train_period"]))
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
    return (f"| {plab[o]}, {'men' if sex == 1 else 'women'} | {num(q['national rates'])}% | {num(q['P5'])}% | "
            f"{num(q['P50'])}% | {num(q['P95'])}% |")


r.h3("Person-level risk model")
r.md(f"""**Discrimination is almost all age.** The exposome of the municipality adds little to the probability that a person dies from each disease.

| Performance | {' / '.join(plab[o] for o in PO)} |
|---|---|
| AUC, age and sex only | {per('auc', 'age_sex', 'cv')} |
| AUC, with the exposome | {per('auc', RM, 'cv')} |
| AUC within age and sex, exposome | {per('auc_within', RM, 'cv')} |
| AUC within age and sex, exposome, leaving one state out | {per('auc_within', RM, 'leave_one_state_out')} |
| AUC within age and sex, state alone | {per('auc_within', 'state', 'cv')} |
| Municipal deviance explained, exposome, % | {per('deviance_explained', RM, 'cv', lambda x: 100 * x)} |
| Municipal deviance explained, state alone, % | {per('deviance_explained', 'state', 'cv', lambda x: 100 * x)} |
| Calibration slope, cross-validated | {per('calibration_slope', RM, 'cv')} |
| Calibration slope, temporal test | {per('calibration_slope', RM, 'temporal')} |

* Values are cross-validated unless stated. The deviance is what the national age-sex rates leave.
* Differences between municipalities are narrowing. Relative risks from an earlier period overstate them.

**Model.** Only age, sex and municipality are known for each person.
A person-level model is then the same as a Poisson model on the municipality × sex × age cells.

* **Data:** deaths of {FITP} at ages {pc['min_age']}+.
* **Offset:** national sex × age rate × person-years.
* **Predictors:** the {pco['variable'].nunique()} mapped exposome variables, as the mean of the 2000 and 2010 censuses.
* **Outcomes:** {', '.join(plab[o] for o in PO)}, and all causes as the competing risk.
* **Comparison models:** state only, exposome plus state, and exposome × sex and × age 80+ interactions.
* **Validation:** {pc['folds']}-fold cross-validation by municipality, leaving one state out, and temporal.
  The temporal test applies relative risks from {TRNP} to {FITP}.""")
nfig("risk_model_performance", "Risk model: AUC within sex × age strata, municipal deviance explained and "
                               "cross-validated calibration by tenths of the predicted relative risk.")
r.table(T("risk_model_performance").drop(columns="outcome"),
        "Performance of each predictor set and validation scheme. Source: `risk_model_performance.tsv`.", digits=3,
        collapsed=True)
r.md(f"""**Absolute risks.** The table shows the lifetime risk at age {pc['map_age']} of dying with the disease as certified cause.
Percentiles are municipalities ranked by predicted relative risk.

| Outcome | National rates | P5 | P50 | P95 |
|---|---|---|---|---|
""" + "\n".join([life(o, 2) for o in PO[:2]] + [life(PO[-1], 1)]) + f"""

The predicted relative risks of the disease and of all-cause mortality enter a period life table.
It uses {FITP} rates, with 80+ open. It also gives the risk over the next {pc['horizon']} years.

**Reading.** The model predicts **certified** death.

* Its map repeats the South / Southeast vs North / Northeast gradient.
  The analyses above trace this gradient largely to diagnosis and registration.
* The predictors describe the municipality, not the person.
  Everyone of the same age and sex in a municipality gets the same risk.
* The coefficients are collinear, as for the colour-or-race shares. Do not interpret them one by one.""")
nfig("risk_model_risks", f"Predicted lifetime and {pc['horizon']}-year risk by age and sex: municipalities at the "
                         "5th, 50th and 95th percentile of the predicted relative risk.")
nfig("risk_model_map", f"Predicted lifetime risk at age {pc['map_age']} per municipality, in quintiles of each map.")

# -- In-hospital
hosp = T("admissions_hospital_outcomes")
hb = hosp[(hosp["scale"] == "period") & (hosp["area"] == "Brazil")].set_index(["outcome", "period"])
r.h3("SUS admissions: in-hospital outcomes")
r.md(f"""The SIH records what happened during the stay.

| Measure | {' → '.join(ADM_P)} |
|---|---|
| Dementia, in-hospital mortality | {arrow([hb.loc[('dementia', p), 'in_hospital_mortality_pct'] for p in ADM_P])}% |
| Dementia, mean stay | {arrow([hb.loc[('dementia', p), 'mean_days'] for p in ADM_P])} days |
| Multiple sclerosis, in-hospital mortality | {arrow([hb.loc[('multiple_sclerosis', p), 'in_hospital_mortality_pct'] for p in ADM_P])}% |

Multiple sclerosis admissions are for infusion therapy.""")
hp = hosp[(hosp["scale"] == "period") & (hosp["area"] == "Brazil")][
    ["period", "label", "admissions", "in_hospital_mortality_pct", "mean_days", "icu_pct", "mean_cost"]]
r.table(hp, "In-hospital outcomes per period, Brazil. Values are crude and cost is in nominal BRL.", digits=3, collapsed=True)

# ---- Next steps ---------------------------------------------------------------------------------------------------
r.h2("Limitations and next steps")
r.md("""* **Ecological design.** Every association is between places, not people.
  Municipal averages hide who is exposed and who dies.
* **Registration and access.** Dementia is under-recorded on death certificates.
  SUS admissions depend on access and on dependence on SUS. Both follow the socioeconomic gradient.
  The robustness checks narrow the gap between ascertainment and risk. They do not close it.
* **Changing definitions.** Some 2022 variables come from different census tables than 2000 and 2010.
  The dictionary notes each difference.
* **Drug dispensing.** CEAF covers only SUS-dispensed drugs after a specialist protocol.
  A few state-months are missing on the DATASUS FTP each year. A patient on two drugs counts twice.

**Next analyses:**

* Seasonality of the deaths, by month of death.
* Further outcome groups: all causes and SINAN.""")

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
     "Neurodegenerative outcomes: events, national rates, SMR / SAR quintiles. Deaths, and admissions_* for SIH"),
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
