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
corr = tsv(inp.maps_correlation)
corr_full = tsv(inp.maps_correlation_matrix)
mfa_eig = tsv(inp.mfa_eigenvalues)
mfa_groups = tsv(inp.mfa_groups)
mfa_load = tsv(inp.mfa_loadings)
mfa_rv = tsv(inp.mfa_rv)
pest = tsv(inp.pesticide_sources)
out_summary = tsv(inp.outcome_summary)
out_quint = tsv(inp.outcome_quintiles, dtype={"mun": str})
exwas = tsv(inp.exwas_change)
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
2. **Outcomes**, one group at a time. The current group is **neurodegenerative diseases** (dementia, Alzheimer
   disease, Parkinson disease) from the Mortality Information System (SIM): standardised mortality ratios per
   municipality and period, and exposome-wide association studies of their change over time.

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
cs["year"] = cs["year"].astype(str)
y_mid = YEARS[1]
c_mid = cs.set_index("year").loc[str(y_mid)]
r.md(f"""Spearman correlations between the mapped variables of each census year (pairwise complete municipalities).
Neighbouring municipalities are alike, so a naive test treats thousands of municipalities as independent and calls
almost every correlation significant. The tests use **Dutilleul's modified t test**: an effective sample size
(n<sub>eff</sub>) computed from the spatial autocorrelation of both variables (Moran's I of the ranks in distance
classes), then Benjamini–Hochberg over the pairs of the year. In {y_mid}, {int(c_mid['strong'])} of
{int(c_mid['pairs'])} pairs had |ρ| > 0.7, but only {int(c_mid['significant'])} were spatially significant (median
n<sub>eff</sub> {num(c_mid['median_n_eff'])} instead of ~5,570): strong correlations that follow the same
north–south gradient are often not significant once spatial structure is accounted for. In the figures, bold =
spatial q < {cfg['exposome']['alpha']} and an asterisk = significant with at least a
{marked_effects[0]} effect (|ρ| ≥ 0.1).""")
r.table(cs, "Correlations per census year (from `results/maps_correlation.tsv`): strong = |ρ| > 0.7; significant "
            "= spatial q < 0.05; marked = significant with |ρ| ≥ 0.1.", digits=3)
top = (corr[corr["marked"]].assign(abs_rho=lambda d: d["rho"].abs())
       .sort_values(["year", "abs_rho"], ascending=[True, False]).groupby("year").head(5))
r.table(top.assign(year=top["year"].astype(str))[["year", "label1", "label2", "rho", "n_eff", "q_spatial"]],
        "The five strongest spatially significant correlations of each census year.", digits=3)
for y in YEARS:
    figure(f"plots/maps_correlation_{y}.png",
           f"Spearman correlations between the mapped variables, {y}; brackets group the variables by map set.",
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
r.h2("Outcome: neurodegenerative diseases")
defs = outcomes["definitions"]
drows = []
for key, d in defs.items():
    if d.get("source", "underlying") == "any_mention":
        codes = (f"{', '.join(d['any'])} on any line of the certificate; deaths with "
                 f"{', '.join(d['exclude_any'])} anywhere left out")
    else:
        codes = f"underlying cause {', '.join(d['codes'])}"
    drows.append({"outcome": key, "label": d["label"], "definition (ICD-10)": codes})
r.md("""Deaths come from the DATASUS Mortality Information System (SIM, 1996–2024; all causes, municipality of
residence). Age is the main risk factor, so each municipality is compared with the deaths **expected** from the
national sex × 5-year-age rates of the same period applied to its population: the standardised mortality ratio
(SMR) is observed / expected, 1 = the national level of that period. Small municipalities have few expected deaths,
so the maps show empirical Bayes SMRs (Poisson–gamma, national prior), pulled towards 1 in proportion to their
noise.""")
r.table(pd.DataFrame(drows), "Outcome definitions (`config.yaml`, `outcomes.definitions`).")

periods = [f"{a}-{b}" for a, b in outcomes["map_periods"]]
s = out_summary[out_summary["period"].isin(periods)].copy()
labels = {k: v["label"] for k, v in defs.items()}
s["outcome"] = s["outcome"].map(labels)
deaths = s.pivot(index="outcome", columns="period", values="deaths_used").reindex(columns=periods)
r.table(deaths.astype(int).reset_index(), "Deaths used per period (known sex and age, municipality in the mesh).")
reg_cols = {"smr_north": "North", "smr_northeast": "Northeast", "smr_center_west": "Center-West",
            "smr_southeast": "Southeast", "smr_south": "South"}
reg = s[["period", "outcome", *reg_cols]].rename(columns=reg_cols)
for c in reg_cols.values():
    reg[c] = reg[c].map(lambda x: f"{x:.2f}")
r.table(reg, "SMR by region (observed / expected deaths of the region's municipalities).", digits=2)
dem = s[s["outcome"] == labels["dementia"]].set_index("period")
lt5 = s.set_index(["outcome", "period"])["expected_lt5_pct"]
r.md(f"""The regional gradient is strong and narrows over time: the dementia SMR of the North went
{arrow(dem['smr_north'].reindex(periods))} and that of the Northeast {arrow(dem['smr_northeast'].reindex(periods))},
while the Southeast went {arrow(dem['smr_southeast'].reindex(periods))}. Low SMRs in the North and Northeast mostly
reflect diagnosis and certification (the "richer = higher SMR" pattern is the opposite of the known epidemiology of
dementia), and the catch-up over time reflects better registration. In {periods[0]} {num(lt5[(labels['dementia'], periods[0])])}%
of the municipalities expected fewer than 5 dementia deaths (Parkinson: {num(lt5[(labels['parkinson'], periods[-1])])}%
even in {periods[-1]}), so their SMRs are strongly shrunk. The last period stops in {outcomes['map_periods'][-1][1]},
before the COVID-19 surge.""")
figure(f"plots/{NEURO}/outcome_smr_map.png",
       "Empirical Bayes SMR in quintiles, rows = periods, columns = outcomes. Cut points are computed for each "
       "outcome × period (printed under each map), because every period has its own national level.")

r.h3("Change and trend ExWAS")
ch = outcomes["change"]
p1, p2 = ch["periods"]
alpha = outcomes["exwas"]["alpha"]
mark = outcomes["exwas"]["mark_min_rr"]
r.md(f"""An exposome-wide association study (ExWAS) of the **change** of each outcome, rather than its level,
asks whether the exposome of earlier census years ({', '.join(map(str, outcomes['exwas']['exposome_years']))})
predicts where mortality above the age-expected level grew or fell. One model per outcome × exposome year ×
mapped variable (z-scored; log first when very skewed):

1. **Change** between {p1[0]}–{p1[1]} and {p2[0]}–{p2[1]}: binomial model of the deaths of the second period out of
   both, offset log(E₂ / E₁), adjusted for the change in the % of ill-defined causes of all deaths (registration
   quality) and state fixed effects, standard errors clustered by state. RR = ratio of SMR₂ / SMR₁ per SD.
2. **Trend** over {ch['annual'][0]}–{ch['annual'][1]}: conditional Poisson model of the annual deaths with
   municipality fixed effects and state-specific trends, adjusted for the annual % of ill-defined causes. RR =
   ratio of the SMR change over {ch['trend_unit']} years per SD.

Benjamini–Hochberg within outcome × exposome year; an effect is marked when q < {alpha} and RR ≥ {mark} or ≤
1/{mark}. The models are not adjusted for the initial SMR (that adjustment invites regression to the mean).""")
ex = exwas[exwas["baseline"].astype(str).isin(["False", "no", "0"])].copy()
ex["outcome"] = ex["outcome"].map(labels)
cnt = (ex.groupby(["approach", "outcome", "exposome_year"])
       .agg(exposures=("exposure", "size"),
            significant=("q_bh", lambda q: int((q < alpha).sum())),
            marked=("marked", "sum")).reset_index())
cnt["exposome_year"] = cnt["exposome_year"].astype(str)
r.table(cnt, "Exposures tested, significant (q < 0.05) and marked per approach × outcome × exposome year.")
yr = max(outcomes["exwas"]["exposome_years"])


def ex_text(approach, outcome_key, k=3):
    d = ex[(ex["approach"] == approach) & (ex["outcome"] == labels[outcome_key])
           & (ex["exposome_year"] == yr) & ex["marked"]]
    up = d.sort_values("rr", ascending=False).head(k)
    down = d.sort_values("rr").head(k)
    f = lambda t: ", ".join(f"{lc(l)} ({num(v)})" for l, v in zip(t["label"], t["rr"]))
    return f"higher {f(up)}; lower {f(down)}" if len(d) else "none marked"


r.md(f"""With the {yr} exposome, the change in dementia and Alzheimer mortality follows the poverty / sanitation /
education axis in the direction of **faster growth in poorer municipalities**: change, dementia: {ex_text('change', 'dementia')};
Alzheimer: {ex_text('change', 'alzheimer')}. The trend model agrees (dementia: {ex_text('trend', 'dementia')}).
Parkinson disease and non-Alzheimer dementia on any line of the certificate have
{int(cnt[cnt['outcome'].isin([labels['parkinson'], labels['dementia_any_mention']])]['marked'].sum())} marked effects
in all. Read together with the SMR maps, this is mainly **registration catching up** where certification of
dementia was poorest, not evidence that deprivation causes a faster rise in dementia mortality.""")
figure(f"plots/{NEURO}/exwas_outcomes_change.png",
       f"Change ExWAS ({p1[0]}–{p1[1]} → {p2[0]}–{p2[1]}): RR per SD of each mapped variable, columns = outcome × "
       f"exposome year; * = marked.")
figure(f"plots/{NEURO}/exwas_outcomes_trend.png",
       f"Trend ExWAS ({ch['annual'][0]}–{ch['annual'][1]}): RR of the SMR change over {ch['trend_unit']} years per SD; "
       f"* = marked.")

# ---- Next steps ---------------------------------------------------------------------------------------------------
r.h2("Limitations and next steps")
r.md("""- **Ecological design.** Every association is between places, not people; municipal averages hide who is
  exposed and who dies.
- **Registration.** Dementia is under-recorded as a cause of death, and recording improves with access to care, which
  follows the socioeconomic gradient. Until registration is separated from risk, socioeconomic associations with
  dementia mortality should be read as ascertainment first.
- **Changing definitions.** Some 2022 variables come from different census tables than 2000 and 2010 (garbage
  collection, formal work, poverty); the dictionary notes each difference.
- **Next analyses** (planned): age-standardised rates and joinpoint trends for Brazil and regions, an
  age–period–cohort model, SMR by income and education fifths, sex-stratified analyses, and more outcome groups from
  SIM, SIH, SINASC and SINAN.""")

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
    (f"results/{NEURO}/outcome_summary.tsv, outcome_national_rates.tsv, outcome_smr_quintiles.tsv",
     "Neurodegenerative outcomes: deaths, national rates, SMR quintiles"),
    (f"results/{NEURO}/exwas_outcomes_change.tsv, plots/{NEURO}/*.png", "Change and trend ExWAS, SMR maps"),
]
r.appendix(outputs, env_files=sorted(inp.envs), config_files=[inp.config], session_file=inp.session)
r.write(sm.output[0])
tmpdir.cleanup()
