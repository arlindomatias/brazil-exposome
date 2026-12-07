# Brazil exposome atlas

An open, reproducible **atlas of the exposome of Brazil's 5,570 municipalities** for the census years 2000, 2010
and 2022, built only from public data. It is meant for researchers who want to study how where people live
(climate, socioeconomic conditions, education, demography, health care, land use, air pollution, disasters) relates
to health. Brazilian public health information systems (DATASUS) record deaths, hospitalisations, births and
notifiable diseases for every municipality, so the same exposome can be linked to many health outcomes.

**Report:** <https://arlindomatias.github.io/brazil-exposome/reports/report.html>. It explains every step, with
the figures, and computes every number from the tables.

The repository has one Snakemake workflow at the root, with two parts:

- **The exposome**: 84 outcome-agnostic municipal variables in 8 layers, plus maps, correlations and a multiple
  factor analysis of the mapped subset. It lives at the root of `data/`, `results/` and `plots/`.
- **Outcomes**, each group in its own sub-folder of `data/`, `results/` and `plots/`:
  - `neurodegenerative_diseases/`: dementia, Alzheimer disease, Parkinson disease and four more neurological causes
    (SIM mortality), plus their SUS hospital admissions (SIH).

Cancer mortality was the first outcome and the proof of concept of the methods. It was **archived on 2026-12-05**:
its ready-to-use tables are in [`data/cancer/`](data/cancer/), and the rest is in the git history (see
[Archived: cancer mortality](#archived-cancer-mortality-proof-of-concept)).

## The atlas

### Aims

1. **Exposome layers**: one table per layer with values for each municipality and census year, with documented
   sources, units, coverage and processing, ready to join to any municipal health outcome.
2. **Outcome layers**: municipal observed and expected counts (age–sex standardised) and SMRs for DATASUS
   outcomes, one outcome group at a time, from generic, configuration-driven code (`scripts/outcomes/`).
3. **Exposome–outcome associations**: the same analysis toolkit for every outcome, so results compare across
   diseases.
4. **Open access**: every aggregated table versioned in this repository (`data/`, `results/`), Excel workbooks of
   the mapped data, and a published report.

### Unit and key

The unit is the **municipality** in the current IBGE division: 5,570 municipalities, boundaries from the IBGE mesh
API. Tables are joined on the **6-digit IBGE code** (`mun`), the format used by DATASUS; 7-digit codes are cut to 6.
States (`uf`, 2 digits) and regions come from [`data/uf_regions.tsv`](data/uf_regions.tsv), and municipality names
from [`data/municipality_names.tsv`](data/municipality_names.tsv). Other geography tables:

- centroids: [`data/municipality_coordinates.tsv`](data/municipality_coordinates.tsv);
- official area (the denominator of every per-km² variable): [`data/municipality_area.tsv`](data/municipality_area.tsv);
- neighbour graph for spatial models: [`data/municipality_neighbours.tsv`](data/municipality_neighbours.tsv).

The reference years are the **census years 2000, 2010 and 2022**. A source without a census-year value uses a
window around it (± 2 years for PM2.5, climate, fire, disasters, SINAN and SIA) or its nearest edition (Censo Agro
2006 → 2010 and 2017 → 2022; CNES in July of 2010 and 2022). Sources that start after 2000 leave 2000 empty.

### Exposome layers

The exposome is built as **one table per layer**: `results/layer_<layer>.tsv` (`mun`, `year`, one column per
variable), with a `_variables.tsv` dictionary per layer. The layers are assembled into:

- [`results/exposome_long.tsv`](results/exposome_long.tsv): every value as `mun`, `year`, `variable`, `value`
  (1,235,505 non-missing values; time-invariant variables repeated in every census year);
- [`results/exposome_dictionary.tsv`](results/exposome_dictionary.tsv): one row per variable (layer, domain, label,
  unit, whether it changes over time, census years with data, municipalities per year, source and notes per year);
- [`results/exposome_dictionary_years.tsv`](results/exposome_dictionary_years.tsv): variable × year statistics
  (n, missing, mean, SD, P5, median, P95, Spearman with the previous census year).

| Layer | Domains | Variables | Source | Census years |
|---|---|---|---|---|
| `physical` | Geography, Climate | Latitude, longitude, mean altitude, relief (altitude SD); mean, maximum and minimum temperature, annual temperature range, humidity, solar radiation, rainfall, dry months (census-year window and 1991–2020 normal) | IBGE mesh; WorldClim 2.1; BR-DWGD | 2000, 2010, 2022 (geography and normals time-invariant) |
| `socioeconomic` | Socioeconomic, Urbanisation, Housing, Occupation, Demography | Income per capita, Gini, poverty, illiteracy, primary and higher education, formal work; urban population, population density; water and sewage, crowding, garbage collection; agriculture, mining, manufacturing work; % aged 65+, dependency ratio, sex ratio | Atlas DH (2000, 2010); Census 2022 (SIDRA); POPSVS | 2000, 2010, 2022 (Gini, urban population, joint water and sewage: 2000, 2010) |
| `ethnicity` | Ethnicity | % white, black, brown, Asian-descendant, indigenous (IBGE colour or race) | Censuses (SIDRA) | 2000, 2010, 2022 |
| `health_supply` | Health-care supply | Hospital and SUS beds, ICU beds, doctors, nurses, CT, MRI, mammographs, Family Health Strategy coverage; distance to ICU, CT and oncology centre; SUS mammograms and Pap smears per woman of the target age; infant vaccination coverage | DATASUS CNES (July); SIA via TabNet; SI-PNI | 2010, 2022 (vaccination 2010 only) |
| `nutrition` | Nutrition | Obesity (BMI ≥ 30) among adults 20–59 assessed in SISVAN; SISVAN coverage of adults | SISVAN (OpenDataSUS) | 2010, 2022 |
| `environment` | Air pollution, Land use | PM2.5, NO2, fire hotspots (2010, 2022); agriculture, soybean, sugar cane, pasture, natural forest and savanna, urban area, mining area | ACAG/WashU SatPM; Anenberg et al. NO2; INPE BDQueimadas; MapBiomas Collection 11 | 2000, 2010, 2022 |
| `pesticides` | Pesticides | % of farm establishments that used pesticides, density per 100 km²; confirmed agricultural and all pesticide poisonings per 100,000 | IBGE Censo Agropecuário 2006, 2017; SINAN | 2010, 2022 |
| `hazards` | Disasters, Drought, Heat | Drought, hydrological and meteorological disaster records per year; people homeless or displaced per 1,000; SPEI-12 and months in severe drought; hot days (TX90p, Tmax > 35 °C) | Atlas Digital de Desastres (S2iD); BR-DWGD | 2000, 2010, 2022 |

SISAGUA drinking-water pesticide results were evaluated and **not used**: most "detections" are laboratory
reporting artefacts (see [`results/pesticide_sources_comparison.tsv`](results/pesticide_sources_comparison.tsv)).
SISAGUA nitrate is undecided. Outcome-specific adjusters, such as the % of ill-defined causes of death, are computed
with each outcome and are not exposome layers.

The `data/` folder also holds analysis copies of the outcome denominators and numerators (git-ignored, rebuilt
from `$DATA`):

- population by municipality × year × sex × 5-year age group (POPSVS 2000–2024);
- SIM deaths by municipality × year × sex × 5-year age group × 3-character ICD-10 cause (1996–2024).

A versioned state-level table, `data/population_uf_sex_age_projection.tsv` (IBGE projections, 5-year groups up to
90+), is the denominator of the age–period–cohort models, which need closed age groups above 80.

### Maps and summaries of the exposome

A subset of the exposome (28 / 39 / 36 variables with values in 2000 / 2010 / 2022) is drawn as municipal maps.
This subset is also **the analysis set**: correlations, the multiple factor analysis and the outcome models use only
these variables (list in `scripts/exposome/map_variables.py`, built from `config.yaml` `maps.grids`).

| Map set (`plots/<set>_municipality_map.png`) | Variables | Rows |
|---|---|---|
| `climate` | Mean temperature, relative humidity, solar radiation, rainfall (continuous, diverging around Brazil's mean) | Census-year windows 1998–2002, 2008–2012, 2020–2024 |
| `socioeconomic` | Income per capita, poverty, garbage collection, inadequate water and sewage (2000/2010) | 2000, 2010, 2022 |
| `education` | Illiteracy (15+), primary and higher education (25+) | 2000, 2010, 2022 |
| `demography` | Aged 65+, population density, formal work, urban population (2000/2010), predominant colour or race | 2000, 2010, 2022 |
| `health` | Hospital beds, infant vaccination (2010), adult obesity (SISVAN), SUS Pap smears and mammograms | 2010, 2022 |
| `health_access` | Doctors, distance to ICU beds, to a CT scanner, to an oncology centre | 2010, 2022 |
| `land_use` | Agriculture, pasture, natural forest and savanna, urban area, mining (MapBiomas) | 2000, 2010, 2022 |
| `air` | PM2.5 (continuous), NO2, fire hotspots (2010/2022), confirmed pesticide poisonings (2010/2022) | 2000, 2010, 2022 |

Except PM2.5 and climate, columns are drawn in **quintile classes**. The cut points are pooled over the rows, so
the same colour means the same range in every year. Variables with many zeros (hospital beds, distances,
agriculture, mining, poisoning) get their own zero class. There is also an altitude map
(`plots/altitude_municipality_map.png`, fixed classes, graticule). Other outputs:

- [`results/maps_data.xlsx`](results/maps_data.xlsx): the values drawn, one sheet per census year, with names, state,
  region, population and the class of each municipality.
- **Population pyramids**: `plots/population_pyramid_{2000,2010,2022}.png` and `results/population_pyramids.tsv`
  (Brazil and the 5 regions; bars = % of the area's population).
- **Correlations**: `plots/maps_correlation_{2000-2010,2022}.png` (two periods instead of one
  matrix per census year: the initial exposome of the outcome analyses = mean of the 2000 and 2010 censuses, and the
  final one = the 2022 census; config `maps.correlation.periods`), `results/maps_correlation{,_matrix}.tsv` and
  `results/maps_correlation.xlsx`. Spearman ρ, with Dutilleul's spatially corrected test and Benjamini–Hochberg over
  the mapped pairs of each year. Bold = spatial q < 0.05; * = significant with |ρ| ≥ 0.1.
- **Multiple factor analysis (MFA)** with the map sets as groups, split into between and within states:
  `results/maps_mfa_*.tsv`, `plots/maps_mfa_groups.png` and `plots/maps_mfa_scores_2d.png` (Dimension 1 × Dimension 2,
  rows = census years, columns = total / between / within states). It shows how municipalities and states move apart
  or closer over the census years. Between-state differences hold 49 / 41 / 42% of the inertia; Dimension 1 is the
  socioeconomic gradient in total and the urban–rural axis within states.

### Outcome layers

| Outcome | Source | Status |
|---|---|---|
| Neurodegenerative mortality: dementia (F00–F03, G30, G31), Alzheimer (G30) and Parkinson (G20) as underlying cause; non-Alzheimer dementia (F01–F03, G31.0/.1/.8) on any line of the certificate, deaths with G30/F00 left out; multiple sclerosis (G35, comparator), vascular (F01), unspecified (F03) and other degenerative (G31) dementia; non-degenerative comparators epilepsy (G40–G41) and stroke (I60–I64) | DATASUS SIM (underlying and multiple causes) | **Current.** Age-standardised rates and joinpoint trends; age–period–cohort models; SMR maps for 2000–2010 and 2015–2019; SMR by income and illiteracy fifths; change ExWAS; sex-stratified versions (below) |
| SUS hospital admissions of the same outcomes as the deaths (main diagnosis; all but the any-mention dementia) | DATASUS SIH/SUS 2008–2024 | **Current.** O/E maps, yearly ASR, change ExWAS ([below](#sus-hospital-admissions-sih)) |
| Cancer mortality (ICD-10 C00–C97, 11 sites); SUS cancer cases (Painel-Oncologia) | DATASUS SIM 1996–2024; Painel-Oncologia 2013–2026 | Done and archived (proof of concept) |
| Deaths of all causes and by cause group (communicable, non-communicable, external, ill-defined) | DATASUS SIM | Planned (all-cause deaths by municipality already in `data/`) |
| Hospitalisations of other cause groups | DATASUS SIH/SUS | Planned |
| Notifiable diseases (e.g. dengue, tuberculosis, leprosy, poisoning) | DATASUS SINAN | Planned |

### Roadmap

1. Neurodegenerative diseases, analyses adapted from the cancer project. Done (2026-12-06): age-standardised rates
   and joinpoint trends, age–period–cohort models, SMR by income and illiteracy fifths, sex-stratified analyses.
   Next:
   - seasonality of the deaths (new SIM extract with the month).
   Done (2026-12-06/07): non-linear, variance-explained and mixture versions of the change ExWAS, immediate cause of death and certificate fields, SUS dispensing of Alzheimer and
   Parkinson drugs (SIA/APAC, CEAF), diagnosis-adjusted change ExWAS, person-level risk model.
2. More outcome groups: all-cause and cause-group mortality, SINAN; robustness (sex, non-linear) of the SIH
   ExWAS. Done (2026-12-06): more neurological causes of death and SUS admissions (SIH), with maps, trends and
   ExWAS. The live-birth outcomes (SINASC), motor neuron disease (G12) and
   Huntington disease (G10) were removed on 2026-12-07.
3. Exposome: decide on SISAGUA nitrate.

## Neurodegenerative diseases

Each outcome has a category (config `outcomes.categories`; table
`results/neurodegenerative_diseases/outcome_definitions.tsv`): **neurodegenerative** (Alzheimer G30, Parkinson G20,
other degenerative G31), **mixed** (all dementias, unspecified dementia F03,
non-Alzheimer dementia by any mention: degenerative and vascular causes together) and **non-degenerative**
comparators (vascular dementia F01, multiple sclerosis G35, epilepsy G40–G41, stroke I60–I64).

Age is the main risk factor. The question is whether the exposome of **earlier census years** (2000, 2010) is
associated with mortality above the level expected for the municipality's age and sex structure.

- **Observed and expected deaths** (`scripts/outcomes/observed_expected.py`). Deaths by municipality of residence
  with known sex and 5-year age group. Expected deaths = national sex × age rates of the same period × the
  municipality's POPSVS person-years, so SMR 1 = the national level of that period. Periods:
  - maps: 2000–2010 and 2015–2019, the same two periods as the change ExWAS (user decision 2026-12-06; the last
    stops before the COVID-19 surge);
  - change: 2000–2010 and 2015–2019 (user decision 2026-12-06: the final period stops before COVID-19 as the maps;
    2000–2005 as initial period was tried and dropped).

  The % of ill-defined causes (R00–R99) of all deaths is computed per municipality and year as a registration
  adjuster. Outputs: `data/neurodegenerative_diseases/outcome_observed_expected{,_annual}.tsv*`,
  `results/neurodegenerative_diseases/outcome_summary.tsv` (deaths, coverage, SMR by region) and
  `outcome_national_rates.tsv`.
- **SMR maps** (`plots/neurodegenerative_diseases/outcome_smr_map.png`, rows = periods, columns = outcomes):
  Poisson–gamma empirical Bayes SMRs (national prior) in quintiles computed per outcome × period
  (`results/neurodegenerative_diseases/outcome_smr_quintiles.tsv`). The South and Southeast have SMRs above 1 and the
  North and Northeast far below (dementia, 2000–2010: North 0.26, South 1.38; 2015–2019: North 0.48, South 1.42). The gap narrows over time as
  registration catches up.
- **Change ExWAS** (`scripts/outcomes/exwas_outcomes_change.py` →
  `results/neurodegenerative_diseases/exwas_outcomes_change.tsv`, `plots/neurodegenerative_diseases/exwas_outcomes_change.png`).
  One model per outcome × mapped variable of the **2000–2010 mean exposome** (z-score; log first when very skewed;
  user decision 2026-12-06): binomial
  model of the deaths of 2015–2019 out of both periods (2000–2010 and 2015–2019), offset log(E₂/E₁), adjusted for the
  change in % ill-defined causes and state fixed effects, SE clustered by state. The annual-trend model (conditional
  Poisson) was dropped on 2026-12-06 (user decision: the change results make more sense). Exposome = mean of the 2000
  and 2010 census years per municipality (rule `exposome_census_mean` → `results/exposome_census_mean.tsv`,
  `exposome_census_mean_variables.tsv`); variables measured in only one of the years (health supply and access, fire,
  pesticides: 2010 only) keep that year's value. It replaces the separate 2000 and 2010 models, whose RRs it
  matched closely (log RR correlation 0.96–0.997).

  Benjamini–Hochberg within outcome; marked when q < 0.05 and RR ≥ 1.1 or ≤ 1/1.1. There is no
  adjustment for the initial SMR (decision 2026-12-05). For dementia and Alzheimer, poverty (RR 1.4 / 1.5 per SD),
  illiteracy (1.3 / 1.4) and inadequate sanitation (1.35 / 1.4) predict a faster rise, and garbage
  collection, formal work and urban population a slower one: registration catching up in poorer municipalities.
  Vascular dementia shows the same axis (poverty RR 1.6). Parkinson and multiple sclerosis have no marked effect;
  epilepsy deaths rise faster in richer, more urban municipalities (illiteracy RR 0.82).
- **Robustness: registration-quality restriction and death / admission concordance** (user request 2026-12-06;
  rules `exwas_outcomes_change_restricted` (both sources, wildcard = % limit) and `exwas_source_concordance` →
  `results/neurodegenerative_diseases/{,admissions_}exwas_outcomes_change_restricted_{10,5}.tsv`,
  `exwas_source_concordance{,_pairs}.tsv`, `plots/neurodegenerative_diseases/{,admissions_}exwas_outcomes_change_restricted_{10,5}.png`,
  `exwas_source_concordance{,_restricted_10,_restricted_5}.png`). The change ExWAS is refitted only in municipalities
  with < 10% (2,296 municipalities for deaths: 79% of the South, 11% of the Northeast) or < 5% (1,002) of all deaths
  from ill-defined causes in the initial period (death registry for both sources). The socioeconomic axis does not
  weaken in well-registered municipalities: dementia / Alzheimer death RR for poverty 1.38 / 1.51 (all) → 1.50 / 1.73
  (< 10%) → 1.38 / 1.75 (< 5%), inadequate sanitation 1.35 / 1.42 → 1.74 / 2.00. So it is not only the catching-up of
  ill-defined deaths; diagnosis and certification of dementia (instead of another defined cause) and competing
  mortality remain possible. Deaths and SUS admissions, two independent systems, agree for dementia and Alzheimer
  (log RR correlation 0.86 / 0.89; 4 / 7 exposures marked in both in the same direction: poverty, illiteracy,
  sanitation, formal work; none opposite), also after the restriction (0.91 / 0.94). For the other outcomes they do
  not agree (Parkinson 0.17, multiple sclerosis 0.06, stroke 0.07): their change
  associations are specific to one system.
- **Non-linearity and variance explained** (user request 2026-12-06; adapted from the cancer project; config
  `outcomes.nonlinear`, `outcomes.variance_explained`; rules `{admissions_,}exwas_change_nonlinear`,
  `{admissions_,}exwas_change_variance`, `{admissions_,}plot_exwas_change_followup`, shared design in
  `scripts/outcomes/change_design.py` → `results/neurodegenerative_diseases/{,admissions_}exwas_outcomes_change_{nonlinear,nonlinear_curves,variance}.tsv`,
  `plots/neurodegenerative_diseases/{,admissions_}exwas_outcomes_change_{nonlinear,variance}.png`).
  *Non-linearity*: each exposure as a natural cubic spline (4 df) vs linear in the same change model; quasi-likelihood
  F test (over-dispersion), non-linear = BH q < 0.05 and ΔQAIC > 10. With ~5,000 municipalities most exposures of
  the frequent outcomes are "non-linear" (dementia deaths 31 of 39, Alzheimer 27), so the shapes matter more than the
  tests: the socioeconomic gradient rises from the 1st to about the 75th percentile and then flattens (poverty,
  illiteracy: dementia RR vs the median 0.65 at P1, 1.44 at P75, 1.40 at P99, where the linear model says 2.04), so
  the linear ExWAS overstates the poorest extreme; income per capita, weak linearly (RR 0.94 per SD, skewed), has a
  strong monotone effect on the spline (dementia 1.30 at P1 → 0.64 at P99); rainfall is U-shaped (dry Northeast and
  wet North both higher).
  *Variance explained*: beta-binomial R2 = 1 − rho(set) / rho(null) (share of the extra-binomial variance of the
  change), in sample and cross-validated (10 random folds; leave one state out). Deaths, 10-fold R2: dementia state +
  adjuster 0.51, exposome 0.55, everything 0.59 (Alzheimer 0.49 / 0.57 / 0.60); the exposome alone transfers to unseen
  states (leave-one-state-out 0.50 / 0.55) but adds little beyond state + % ill-defined (best single exposure: higher
  education, +0.08 / +0.12): the same geography, largely. Admissions: everything explains 0.13 for dementia and ~0 for
  Alzheimer, and nothing transfers between states. Rare outcomes (multiple sclerosis) have little
  extra-binomial variance and the models overfit (negative cross-validated R2).
- **Mixtures** (user request 2026-12-06; quantile g-computation as in the cancer project; config `outcomes.mixtures`;
  rules `{admissions_,}exwas_change_mixtures{,_controls}`, `exwas_mixtures_summary` →
  `results/neurodegenerative_diseases/{,admissions_}exwas_outcomes_change_{mixtures,mixture_weights}{,_controls}.tsv`,
  `plots/neurodegenerative_diseases/exwas_mixtures.png`). Every member of a set in quartiles in one change model
  (adjuster, state, clustered CI), members oriented so that higher = more deprivation / less health-care supply;
  psi = RR of the change when the whole set rises by one quartile. Socioeconomic deprivation (poverty, income,
  sanitation, garbage, illiteracy, schooling, formal work, urban population): dementia / Alzheimer deaths psi 1.29 /
  1.37, admissions 1.95 / 1.73, against 1.06–1.15 for the control outcomes (all causes 1.08, ischaemic heart 1.15,
  cancer 1.11) and 1.02 for Parkinson: the joint socioeconomic effect is specific to dementia, about 2–4 times the
  general one on the log scale. Within the set the weights are unstable (collinear members swap sign between
  sources), so no single member stands out; income, higher education and illiteracy carry most of the positive weight
  for deaths. Less health-care supply: dementia / Alzheimer deaths 1.22 / 1.24 (controls 1.06–1.10). The environment
  set goes the other way (dementia 0.80, Alzheimer 0.69: rural, forested, rainy places, collinear with the
  socioeconomic axis), and the whole-exposome mixture is unstable (wide CIs: strongly correlated members cancel).
- **Control outcomes** (user request 2026-12-06; config `outcomes.negative_controls`, rules
  `{admissions_,}outcome_observed_expected_controls`, `{admissions_,}exwas_outcomes_change_controls`,
  `sih_admissions_cause_controls`, `exwas_negative_controls` → `results/neurodegenerative_diseases/exwas_negative_controls{,_rr}.tsv`,
  `plots/neurodegenerative_diseases/exwas_negative_controls.png`). The change ExWAS is refitted, with the same model,
  periods, adjuster and exposome, for outcomes outside the neurological set at ages 60+: all causes and all defined
  causes (deaths only: all-cause admissions are the admission adjuster), ischaemic heart disease, cancer and external
  causes / injuries, plus stroke. The controls show the same socioeconomic pattern (log RR correlation with dementia
  0.86–0.94 for deaths, except injuries 0.60) but much weaker: for the exposures marked for dementia the control log RR
  is 0.2–0.5 of the dementia one (poverty RR deaths: dementia 1.38, Alzheimer 1.51, all causes 1.10, defined causes
  1.11, ischaemic heart 1.16, cancer 1.14, stroke 1.12, injuries 1.08; admissions: dementia 2.50, Alzheimer 2.59,
  ischaemic heart 1.22, cancer 1.14, injuries 1.08, stroke 1.00). Part of the gradient is a general catching-up of the
  poorer municipalities (mortality, certification and SUS access converging), common to every cause of old age; the
  dementia and Alzheimer gradients are 2–5 times stronger on the log scale, so most of them is specific to these
  diagnoses (diagnosis and certification of dementia in particular, or the disease itself).
- **Age-standardised rates and joinpoint trends** (`scripts/outcomes/age_standardised_rates.py`, `joinpoint.py` →
  `results/neurodegenerative_diseases/asr_by_year.tsv`, `joinpoint_*.tsv`, `plots/neurodegenerative_diseases/asr_joinpoint.png`,
  `joinpoint_aapc.png`). Yearly direct ASR 2000–2024 (Segi–Doll world standard; also a 60+ truncated ASR, because the
  standard gives 80+ only 1% of the weight) for Brazil and the regions by sex, with ill-defined causes and all causes
  as reference series. Deaths of an unknown municipality of a known state count for that state; deaths of unknown
  age (dementia: 90 of 456,000) are left out. Joinpoint regression of ln ASR (weighted least squares, up to 4
  joinpoints, BIC selection, as the NCI Joinpoint program but not the program itself), with sensitivity scenarios
  before COVID-19 and without 2020–2022. Dementia ASR rose from 1.55 to 9.29 per 100,000 (AAPC +7.8%; APC 14.9% in
  2000–2006, 10.1% in 2006–2010, 4.2% in 2010–2024); Alzheimer +8.9%, Parkinson +4.0%, non-Alzheimer dementia (any
  mention) +5.6% a year. The North and Northeast rose 11–15% a year against 6% in the Southeast, while ill-defined
  causes fell (−5.7% a year; Northeast −7.6%): most of the rise is registration and diagnosis catching up, slowing
  after 2010. The COVID-19 years barely change the AAPC.
- **Age–period–cohort models** (`scripts/outcomes/apc_model.py` → `results/neurodegenerative_diseases/apc_*.tsv`,
  `plots/neurodegenerative_diseases/apc_effects.png`, `apc_effects_sex.png`). Three quarters of the dementia deaths
  happen at 80+, where POPSVS has only an open group, so the models use the IBGE 2024 population projections by state
  (5-year groups to 90+; at 60+ identical to POPSVS) and a second SIM extraction by state with ages to 90+. Poisson
  APC model for ages 60–89 (71% of the dementia deaths, 84% of Parkinson; 90+ is open and left out), periods
  2000–2004 … 2020–2024 and 10 birth cohorts 1915–1960, for Brazil and the regions and for Brazil by sex. Reported as
  the estimable functions of the NCI APC Web Tool: net and local drifts, period and cohort rate ratios (curvature +
  net drift, relative to the middle level), longitudinal age curve and curvature tests. Net drift: dementia +5.4% a
  year, Alzheimer +6.0%, Parkinson +2.8%, ill-defined causes −5.7%. The local drift grows with age (dementia 4.0% at
  60–64, 8.1% at 85–89), the period rate ratio flattens over time, and the North and Northeast drift at ~10–11% a
  year against 3.9% in the Southeast. The linear trend cannot be split between period and cohort (the APC
  identification problem), so the rising cohort rate ratios are not evidence of a generational effect.
- **SMR by socioeconomic fifth** (`scripts/outcomes/smr_by_fifth.py` → `results/neurodegenerative_diseases/smr_by_fifth.tsv`,
  `smr_fifth_summary.tsv`, `plots/neurodegenerative_diseases/smr_by_fifth.png`, `smr_fifth_ratio_regions.png`).
  Municipalities are cut into population-weighted fifths of income per capita and illiteracy of the census year at
  or before the start of each map period (2000 for 2000–2010, 2010 for 2015–2019), over Brazil and
  within each region. SMR of a fifth = observed / expected deaths, with the % of ill-defined deaths of the fifth, the
  ratio of the highest to the lowest fifth, and a quasi-Poisson trend per fifth with and without the % ill-defined.
  The dementia SMR of the richest fifth was 11 times that of the poorest in 2000–2010 (1.84 vs 0.17) and 3.7 times
  in 2015–2019 (1.46 vs 0.40), while ill-defined causes in the poorest fifth fell from 24% to 9% of deaths. The
  gradient persists within the South and Southeast (ratio ~2), for Parkinson (3.3) and after the ill-defined
  adjustment: access to diagnosis and certification, and competing mortality, not a protective effect of poverty.
- **Sex-stratified analyses** (`scripts/outcomes/sex_comparison.py` → `results/neurodegenerative_diseases/exwas_sex_heterogeneity.tsv`,
  `smr_by_sex.tsv`, `asr_sex_ratio.tsv`, `plots/neurodegenerative_diseases/asr_sex_ratio.png`,
  `exwas_sex_comparison.png`). Observed and expected deaths and the change ExWAS refitted within men and
  within women (national rates of each sex; `*_male`, `*_female` files), then compared with a z test of the
  difference of the log RR (Benjamini–Hochberg). For dementia and Alzheimer no exposure differs between the
  sexes (RRs correlate at 0.97–0.99); no heterogeneous pair, and regional SMRs are alike in men and women. The female/male ASR ratio of
  Alzheimer rose from 1.11 (2000) to 1.25 (2024) and of dementia from 1.00 to 1.19; Parkinson stays near 0.5. At
  60–89 the dementia rates of men and women are similar: the female excess is in the oldest ages.
- **More neurological causes of death** (config `outcomes.definitions`; run through every analysis above; maps in
  `plots/neurodegenerative_diseases/outcome_smr_map_more.png` and, for the comparators, `outcome_smr_map_comparators.png`): multiple sclerosis (G35, a
  non-degenerative comparator), vascular
  (F01), unspecified (F03) and other degenerative (G31) dementia. AAPC 2000–2024: multiple
  sclerosis −1.6% (the only falling series), vascular dementia +5.3%, unspecified +4.2%, other
  degenerative +6.0%. In the South, unspecified dementia drops after 2012 while G31 rises: a coding shift from F03 to
  G31, not a change in disease. Where the empirical-Bayes prior variance is ~0 (too few deaths), SMR maps are grey and
  APC models are skipped below 1,000 deaths at 60–89. Epilepsy and stroke were added on 2026-12-06 as non-degenerative
  comparators, so deaths and admissions share one outcome list: epilepsy death ASR +3.5% a year, stroke −2.8%. Stroke
  barely varies between regions and has no marked exposure; epilepsy deaths rise faster in richer, more urban
  municipalities (illiteracy and poverty RR ~0.8).

### Diagnosis and certification

If poorer municipalities had fewer dementia deaths only because dementia is diagnosed and certified less there, an
indicator of **diagnosed** disease that does not depend on the death certificate should show the same deficit. Two
sources were added (config `outcomes.diagnosis`).

- **Drug dispensing (CEAF)** (rules `download_sia_am`, `ceaf_dispensing_year`, `ceaf_dispensing`, `ceaf_treatment`;
  `scripts/pharmacy/`, `scripts/outcomes/ceaf_treatment.py`). The Specialised Component of Pharmaceutical Assistance
  dispenses anti-dementia, anti-parkinsonian and multiple-sclerosis drugs free of charge after a specialist diagnosis
  (SIA APAC-medication files, 2008–2024). Unit: treated person-years (patient-drug-months / 12), standardised like
  the deaths (O/E from the national sex × age rates; ages 60+ for the dementias and Parkinson) in 2010–2012 and
  2015–2019. Alzheimer treatment peaked at 361 per 100,000 aged 60+ in 2012 and fell to 218 in 2024 (the number
  treated is flat while the older population grows). In 2015–2019 the treatment ratio has the **same income gradient
  as the deaths**, only steeper: Alzheimer O/E in the poorest fifth 0.18 (treatment) vs 0.42 (deaths), in the richest
  1.35 vs 1.29; deaths per treated person 2.3 in the poorest fifth and 0.96 in the richest. Across municipalities the
  treatment ratio follows the death ratio (Spearman 0.53 for Alzheimer, 0.52 for dementia) much more than the
  admission ratio (0.18 / 0.22). Outputs: `results/neurodegenerative_diseases/ceaf_{summary,rates,regions,fifths,correlation}.tsv`,
  `plots/neurodegenerative_diseases/ceaf_treatment.png`.
- **Death certificates** (rules `sim_certificate_year`, `sim_certificate`, `certificate_analysis`;
  `scripts/mortality/certificate_analysis.py`). Place of death, medical assistance, autopsy and certifier by
  municipality, and the codes written on each certificate line (by state). Among deaths with Alzheimer disease as
  underlying cause in 2015–2019, 57% happened at home in the poorest income fifth and 22% in the richest. The
  immediate cause (line A) is most often sepsis (A41, 22%) or respiratory failure (J96, 19%). Outputs:
  `results/neurodegenerative_diseases/certificate_{indicators,fifths,lines}.tsv`,
  `plots/neurodegenerative_diseases/certificate_indicators.png`.
- **Change ExWAS adjusted for diagnosis** (rule `exwas_change_diagnosis`,
  `scripts/outcomes/exwas_change_diagnosis.py`). The death change model was refitted with the change in hospital
  deaths and in medically assisted deaths (certificate), with the CEAF treatment ratio of both periods, and with
  both. The certificate covariates barely move the results (Alzheimer marked exposures 13 → 14). Adjusting for
  treatment shrinks the log RRs to 76% (Alzheimer) and 72% (dementia) of the published ones (median): poverty RR
  1.51 → 1.43 and 1.38 → 1.31, marked exposures 13 → 9 and 11 → 7. Municipalities with more treated patients in
  2010–2012 had a smaller later rise in deaths (RR per SD of the initial treatment ratio 0.86 for Alzheimer, 0.89
  for dementia): where diagnosis was already in place, there was less to catch up. Outputs:
  `results/neurodegenerative_diseases/exwas_change_diagnosis{,_summary,_covariates}.tsv`,
  `plots/neurodegenerative_diseases/exwas_change_diagnosis.png`.

Reading: diagnosed-and-treated disease is distributed like certified deaths, so a good part of the socioeconomic
gradient is access to diagnosis; it accounts for 24–28% of the change associations (median log RR), not all of them.
Limits: CEAF covers only SUS-dispensed drugs after a specialist protocol, a few state-months are missing on the
DATASUS FTP each year, and a patient on two drugs counts twice.

### Person-level risk model

Rules `risk_model` and `plot_risk_model` (`scripts/outcomes/risk_model.py`, config `outcomes.prediction`) estimate a
person's probability of dying with dementia, Alzheimer disease or Parkinson disease as certified cause from age, sex
and the exposome of the municipality of residence. With only these three things known per person, the person-level
model equals a Poisson model on municipality × sex × age cells (deaths 2015–2019, ages 40+; offset = national sex ×
age rate × person-years; 39 mapped exposome variables, mean of the 2000 and 2010 censuses). Validation: 10-fold
cross-validation by municipality, leave one state out, and temporal (relative risks from 2010–2014 applied to
2015–2019). Predicted relative risks of the disease and of all-cause mortality (competing risk) enter a period life
table that gives lifetime and 10-year risks.

- Discrimination is almost all age: overall AUC 0.950 → 0.955 for dementia when the exposome is added. Among people
  of the same age and sex the exposome AUC is 0.61 / 0.60 / 0.60 (dementia / Alzheimer / Parkinson; 0.59 leaving one
  state out), and it explains 52 / 52 / 30% of the municipal deviance (state alone 22 / 21 / 4%).
- Calibration slope 0.91 / 0.95 / 0.94 cross-validated, 0.76 / 0.73 / 0.87 in the temporal test (municipal
  differences are narrowing).
- Lifetime risk at 60, women: dementia 4.4% at the national rates, 1.2 / 3.0 / 6.1% in municipalities at the 5th /
  50th / 95th percentile; Alzheimer 3.6% (1.0 / 2.6 / 5.1%). Parkinson, men: 0.55% (0.21 / 0.38 / 0.69%).
- The model predicts **certified** death, so it carries the diagnosis and registration gradient; predictors are
  municipal (same risk for everyone of the same age and sex in a municipality) and the coefficients are collinear.

Outputs: `results/neurodegenerative_diseases/risk_model_{performance,calibration,coefficients,percentiles,municipality}.tsv`,
`plots/neurodegenerative_diseases/risk_model_{performance,risks,map}.png`.

### SUS hospital admissions (SIH)

SUS-financed admissions (AIH type 1, competence year 2008–2024) by municipality of residence × sex × 5-year age ×
diagnosis (`scripts/hospital/`; personal fields are never read). **Every death analysis above is run on the
admissions with the same scripts** (user request 2026-12-06): the Snakefile defines each outcome rule twice, for
`deaths` and `admissions` (rules `admissions_<rule>`, files `admissions_<name>` in the same folders), and
`scripts/outcomes/source.py` switches the wording and the source-specific columns. Config `admissions` only overrides
what has to differ; the outcome list, categories, EB smoothing, ExWAS, joinpoint method and APC ages are shared.

| Death analysis | Admission version |
|---|---|
| Underlying cause / any certificate line | Main diagnosis / main or secondary diagnosis (`DIAG_SECUN`, plus `DIAGSEC1–9` from 2015: a break in the any-mention series) |
| SMR maps 2000–10, 2015–19 | SAR (standardised admission ratio) maps 2008–10, 2015–19 (`admissions_smr_map{,_more,_comparators}.png`) |
| % ill-defined deaths as registration adjuster | All-cause SUS admission O/E of the municipality (access to and dependence on SUS hospitals) |
| ASR + joinpoint 2000–2024 (≤ 4 joinpoints) | 2008–2024 (≤ 3 joinpoints; COVID scenarios ≤ 2) |
| APC 2000–2024, ages 60–89 | 2010–2024 (three 5-year periods), ages 60–89 |
| SMR by fifth, change ExWAS (2000–10 → 2015–19), sex-stratified | Same; change ExWAS 2008–10 → 2015–19 |

Admission-only extra: `results/neurodegenerative_diseases/admissions_hospital_outcomes.tsv` (in-hospital mortality,
length of stay, ICU use and amount paid by outcome × period / year × area; crude).

Results: the South has the highest SAR for every outcome (dementia 1.52 → 1.59) and the North / Northeast the lowest,
and the socioeconomic gradient is steep (dementia SAR richest / poorest income fifth 9.7 in 2008–10, 3.6 in 2015–19): access and SUS
dependence on top of disease and diagnosis. Age-standardised admission rates are flat for dementia (AAPC −0.2%) and
Parkinson (+0.1%), rise for Alzheimer (+4.9%) and multiple sclerosis (+9.5%: infusion
therapy, in-hospital mortality 2.1% → 0.8%), and fall for vascular dementia (−3.9%). In-hospital mortality of
dementia admissions 4.5% → 8.5% (2008–10 → 2015–19). The change ExWAS (2008–2010 → 2015–2019, user decision
2026-12-06) with the 2000–2010 mean exposome repeats the death pattern, stronger: dementia / Alzheimer poverty RR 2.5 / 2.6,
illiteracy 1.9 / 2.3, inadequate sanitation 2.9 / 3.3; formal work and PM2.5 below 1. Parkinson admissions also rise
faster in poorer municipalities (poverty 1.4). Multiple-sclerosis admissions rise with the % brown (RR 1.9) and fall
with the % white (0.51): the spread of infusion care. Stroke and any-mention dementia: nothing marked; epilepsy: one. No exposure
differs between sexes.

## Data

### Sources at a glance

"Period" gives the years the source offers and, after the arrow, the years used. Heavy raw files live under
`$DATA/<dataset>/` and API downloads under `cache/`; neither is versioned. The sources of the archived cancer
project (cancer SQLite database, Painel-Oncologia, INMET stations) are listed in the archived section.

| Platform / database | Variables obtained | Period (available → used) | Granularity | Processing / cleaning | Comments |
|---|---|---|---|---|---|
| **DATASUS SIM**, national files `DORES/DOBR*.dbc` (Ministry of Health), all causes | Deaths by year × municipality of residence × sex × 5-year age group × underlying cause (3-character ICD-10) | 1996–2024 → 1996–2024 | Municipality | Rules `sim_deaths_year` + `sim_deaths` → `data/deaths_municipality_sex_age_cause.tsv.gz` (git-ignored, 67 MB); only CODMUNRES, SEXO, IDADE, CAUSABAS read; Rio de Janeiro administrative regions 3345xx (1996–1998) recoded to 330455; unknown sex = 0, unknown age = empty | 34,277,407 deaths 1996–2024; source of every underlying-cause outcome (neurodegenerative: dementia, Alzheimer, Parkinson); codes outside the mesh kept (mostly "municipality unknown" xx0000: 0.9% in 1996, 0.15% in 2024) |
| **DATASUS SIM**, same files, multiple causes | Deaths with a code anywhere on the certificate (underlying cause, lines A–D and II) by year × municipality of residence × sex × 5-year age group | 1996–2024 → 2000–2024 | Municipality | Rules `sim_multiple_cause_year` + `sim_multiple_cause` → `data/neurodegenerative_diseases/deaths_multiple_cause.tsv.gz` (git-ignored); codes searched as prefixes of each line (config `outcomes.definitions`, source `any_mention`) | Non-Alzheimer dementia on any line: deaths with G30 or F00 anywhere are left out. Certificate lines are blank in ≤ 0.3% of deaths from 2000 on |
| **DATASUS POPSVS** (Ministry of Health / IBGE estimates) | Resident population by sex and single year of age (0–79, 80+) | 2000–2024 → 2000–2024 | Municipality | Read from the zip files; root exposome: municipal population density, % aged 65+, dependency ratio and sex ratio for 2000, 2010, 2022; analysis copy `data/population_municipality_sex_age.tsv.gz` (municipality × year × sex × 5-year group, 2000–2024; git-ignored, 20 MB), also used for the population pyramids and as the denominator of the outcomes | Starts in 2000, so rates cover 2000–2024; the older 1990s estimates use another method and were not joined (outcome periods start in 2000) |
| **IBGE Projeções da População**, revision 2024 (`ftp.ibge.gov.br/Projecao_da_Populacao/Projecao_da_Populacao_2024/projecoes_2024_tab1_idade_simples.xlsx`) | Resident population by sex and single year of age (0–89, 90+) | 2000–2070 → 2000–2024 | Brazil, regions, states (states used) | Rule `download_population_projection`; states, men and women kept; 5-year groups up to 90+ → `data/population_uf_sex_age_projection.tsv`; the states add up to the Brazil rows; ages 60+ identical to POPSVS (ratio 1.000 in every state × year) | Used only for the age-period-cohort models of the outcomes, which need closed age groups above 80 (POPSVS stops at 80+; ~75% of dementia deaths happen at 80+) |
| **DATASUS SIM**, same files, outcome series by state | Deaths of each outcome and reference series (ill-defined causes, all causes) by year × state of residence × sex × 5-year age group up to 90+ | 1996–2024 → 2000–2024 | State | Rules `sim_outcomes_state_age_year` + `sim_outcomes_state_age` → `data/neurodegenerative_diseases/deaths_state_sex_age.tsv.gz` (git-ignored); same definitions as the municipal outcome counts | For the age–period–cohort models (the municipal table stops at 80+). In 2019, 30% of the dementia deaths were at 90+ |
| **DATASUS SIH/SUS**, reduced AIH files `RD<UF><yy><mm>.dbc` | SUS admissions (AIH type 1, competence year) by year × municipality of residence × sex × 5-year age group × main diagnosis (3-character ICD-10): admissions, in-hospital deaths, days, ICU admissions, cost | 2008–2026 → 2008–2024 | Municipality | Rules `download_sih`, `sih_admissions_year` → `data/sih_admissions/<year>.tsv.gz` (git-ignored, kept per year), summary `results/sih_admissions_summary.tsv`; `sih_outcomes_year` re-reads the files for the outcome series (secondary diagnoses for any mention; state × age to 90+ for APC); personal fields never read; long-stay continuations (type 5) left out; Federal District regions → 530010 | 197,914,729 admissions 2008–2024 (~20 GB of raw files in `$DATA/datasus_sih/`); covers only SUS-financed admissions |
| **DATASUS SIA/SUS**, APAC-medication files `AM<UF><yy><mm>.dbc` | CEAF drug dispensing (anti-dementia, anti-parkinsonian, multiple-sclerosis drugs) by year × municipality of residence × sex × 5-year age group × outcome: patient-drug-months | 2008–2024 | Municipality | Rules `download_sia_am` (with manifest), `ceaf_dispensing_year`, `ceaf_dispensing` → `data/neurodegenerative_diseases/ceaf_dispensing.tsv.gz` (git-ignored), summary `results/neurodegenerative_diseases/ceaf_summary.tsv`; aggregates only, personal fields never written | 16 GB of raw files; 2–6 state-months missing per year on the FTP; SUS-dispensed drugs only; a patient on two drugs counts twice |
| **DATASUS SIM**, same files, certificate fields | Place of death, medical assistance, autopsy and certifier by year × municipality × cause group; ICD-10 codes on certificate lines A–D and part II by state | 1996–2024 (lines blank in 1996–1997) | Municipality (circumstances), state (lines) | Rules `sim_certificate_year` + `sim_certificate` → `data/neurodegenerative_diseases/sim_certificate{,_lines}.tsv.gz` (git-ignored), summary `results/neurodegenerative_diseases/sim_certificate_summary.tsv` | Used for the certification indicators and the diagnosis-adjusted change ExWAS |
| **Segi–Doll world standard population** | Age weights for direct standardisation | Fixed | — | 85+ merged into 80+ (POPSVS stops at 80+) | `data/standard_population_segi.tsv`; kept from the cancer project; used for the age-standardised rates of the outcomes |
| **Atlas do Desenvolvimento Humano** (PNUD/IPEA/FJP), via **Ipeadata** API | Income per capita, Gini, poverty, illiteracy, primary and higher education, formal work, urban population, inadequate water/sewage, crowding, garbage collection, employment in agriculture/manufacturing/mining, life expectancy | Census years 1991, 2000, 2010 → 2000 and 2010 (socioeconomic layer, 15 series; life expectancy 2000/2010 kept in `data/life_expectancy_municipality.tsv`) | Municipality | JSON series parsed; ratios computed where needed (urban population = urban / total) | 6 municipalities created after 2000 have no value. No municipal update from the 2022 census: 2022 comes from the Census 2022 SIDRA tables (next row). Life expectancy is not part of the exposome (an outcome) |
| **DATASUS CNES** (Cadastro Nacional de Estabelecimentos de Saúde), public FTP `dissemin/publicos/CNES/200508_/Dados/` | Hospital and SUS beds (LT), ICU beds (LT), doctors and nurses (PF), Family Health Strategy teams (EP), CT/MRI scanners and mammographs (EQ), CACON/UNACON oncology habilitations (HB) | August 2005 → July 2010 and July 2022 (census reference month; 2000 empty) | Establishment → municipality where it is located (5,570; DF administrative regions merged into Brasília) | .dbc per type × state read with pyreaddbc; active teams and habilitations of the month; distinct professionals per municipality; rates on the POPSVS population of the year; ESF coverage = teams × 3,450 / population (capped at 100%); great-circle distance between centroids to the nearest municipality with ICU beds, a CT scanner, an oncology centre | Only aggregate counts are kept (the PF files hold names and registration numbers and stay in `$DATA`). Supply where the service is, not where residents use it |
| **DATASUS SIA/SUS** via TabNet, "Produção Ambulatorial do SUS por local de residência" (`sia/cnv/qbbr.def`) | Approved SUS mammograms (0204030030, 0204030188) of women 50–69 and cervical cytology (0203010019, 0203010086) of women 25–64 | January 2008 → 2008–2012 and 2020–2024 (processing year; 2000 empty) | Municipality of residence | One TabNet query per exam × year (12 monthly files); per woman of the target age per year (POPSVS), mean of the window | SUS only; repeated exams count again; ratios, not the share of women screened |
| **DATASUS SI-PNI** coverage files `PNI/DADOS/CPNIBR<yy>.DBF` | Doses applied and target population: hepatitis B, polio, DTP/Hib (dose 3, < 1 year), rotavirus (dose 2), MMR (dose 1, 1 year) | 1994–2019 → 2008–2012 (2010 only; 2022 empty) | Municipality of vaccination (DF administrative regions merged into Brasília) | Per vaccine doses / target population over the window; mean of the 5 coverages | Official coverage definition (place of vaccination, can exceed 100%); BCG left out (given in maternity hospitals) |
| **SISVAN** nutritional-status records, OpenDataSUS S3 `SISVAN/estado_nutricional/sisvan_estado_nutricional_<year>.zip` | Weight, height, BMI and nutritional classification per assessment | 2008–2023 → 2010 and 2022 (census years; 1.2 and 3.9 GB zips, 14 M and 46 M rows) | Person (pseudonymised) → municipality of the assessment | Adults 20–59, pregnant women and BMI outside [10, 70) excluded; last assessment per person and year; obesity = BMI ≥ 30 (agrees with the SISVAN class); coverage = adults assessed / POPSVS 20–59; prevalence empty when < 30 adults assessed | Only municipal counts are kept. Describes primary-care users and cash-transfer families (coverage 5.6% of adults in 2010, 17.1% in 2022, when e-SUS APS records joined), not all adults |
| **IBGE Censo Agropecuário** 2006 and 2017 (SIDRA tables 1459 and 6851) | Farm establishments, total and that used pesticides in the reference year | 2006 → census year 2010, 2017 → 2022 (2000 empty) | Municipality (5,548 in 2006, 5,563 in 2017) | SIDRA API; "-" = 0; share of establishments that used pesticides and their density per 100 km² of municipal area | Use, not quantity: no municipal data on volume or active ingredient. Brazil 27.0% (2006) → 33.1% (2017) |
| **DATASUS SINAN**, exogenous intoxication notifications (IEXO), national files (finals to 2022, preliminary 2023–2024) | Confirmed intoxications by toxic agent and municipality of residence (only ID_MN_RESI, AGENTE_TOX, CLASSI_FIN, NU_ANO read) | 2007–2026 → 2008–2012, 2020–2024 | Municipality | Confirmed (CLASSI_FIN 1) agricultural pesticide poisonings (AGENTE_TOX 02) and all pesticides (02–05) per 100,000 person-years of each census-year window; DF administrative regions → 530010 | 2000 empty (starts 2007); notifications grew ~4× 2010 → 2022 (reporting), pesticide cases much less (agricultural 2,140 → 2,499) |
| **SISAGUA**, semestral control analyses (Ministry of Health open data; yearly CSV on the S3 bucket of the SUS open-data portal) | Pesticide (27 active ingredients) and nitrate analyses of treated drinking water by the water suppliers | 2014–2025 → 2020–2024 (around 2022) | Supply solution → municipality (DF regions merged into Brasília) | Raw-water intake excluded; every pesticide result kept and counted by kind (censored, numeric, numeric equal to the LD/LQ, in samples with ≥ 10 pesticides "quantified", above the VMP) | **Not used for pesticides** (decision 2026-12-05). 56% of municipalities monitored, mostly S/SE; 97% of the numeric pesticide results sit in samples with ≥ 10 pesticides quantified (banned organochlorines included) and 60% equal the lab limit: unreliable as detections. Compared with the Censo Agro in `results/pesticide_sources_comparison.tsv` |
| **IBGE SIDRA**, Census 2022 tables 10295, 10296, 10135, 10061, 10266, 9940, 9541, 6909, 7555, 10262 | 2022 counterparts of the Atlas variables: mean household income per capita, poverty (≤ 1/4 minimum wage or no income), illiteracy 15+, primary and higher education 25+, formal work (contributors to social security), crowding, garbage collection, employment in agriculture/mining/manufacturing; plus water not from the general network and inadequate sewage | 2022 → 2022 | Municipality | One API query per variable (config `socioeconomic.variables`); value or 100 × sum(numerator categories) / sum(denominator categories); SIDRA "-" = 0, "X"/".."/"..." = missing; income deflated to R$ of August 2010 by the IPCA | Sample results (2025). Definitions differ from the Atlas for poverty, formal work (14+), garbage collection (all households) and the occupation shares (14+ instead of 18+): see `results/layer_socioeconomic_variables.tsv`. No municipal Gini or urban population: empty in 2022. |
| **IBGE SIDRA**, IPCA table 1737 | IPCA price index (variable 2266) | 1979–present → August 2010 and July 2022 | Brazil | Ratio of the two months = income deflator (0.4854) | Converts Census 2022 income to the Atlas DH unit (R$ of August 2010) |
| **IBGE SIDRA**, census colour or race tables 136 (2000) and 9605 (2010, 2022) | Resident population by colour or race (white, black, brown, Asian-descendant, indigenous; self-declared) | 1991–2022 → 2000, 2010, 2022 | Municipality | Share of each category in the total resident population (total includes the undeclared); 2000 sample-expanded (sample question), 2010 and 2022 universe (table 136 has the 2010 sample, up to 12 points different in small municipalities: not used) | Asian-descendant share overcounted in 2010 (medians ~10 times 2000 and 2022 in every region): noted in the dictionary; only the 5 IBGE categories (no quilombola or the broader 2022 indigenous count) |
| **IBGE** mesh API v3 (malhas) | Municipal and state boundaries (current) | Current division (5,570 municipalities) → same | Municipality, state | Quality `minima`; area-weighted centroids of the outer rings; area with a cos-latitude approximation; queen-contiguity neighbour graph (2 islands linked to the nearest municipality) | Used for maps, coordinates, spatial models; centroid = geometric centre, not the municipal seat; its area is NOT used for densities (the `minima` mesh shrinks some small municipalities, e.g. Taboão da Serra 0.6 vs 20.4 km²) |
| **ACAG / WashU SatPM** V6.GL.03 | Annual mean surface PM2.5 (satellite-derived) | Annual 0.01° grid, 1998–2024 → 1998–2002, 2008–2012, 2020–2024 | 0.01° grid; aggregated to municipality | Mean of the cells whose centre falls inside the municipality (nearest cell for 2 small islands); mean of the years within ±2 of the census year; normal = mean of the annual values 1991–2020 | CC BY 4.0 |
| **Surface NO2**, Anenberg et al. 2022 (Mohegh & Anenberg, figshare 12968114 v4), global 1 km GeoTIFFs; downloaded by hand (figshare refuses automated downloads) | Annual mean surface NO2 (ppb; satellite columns + land use, downscaled) | 1990, 1995, 2000, 2005–2020 → 2000, 2008–2012, 2018–2020 | 0.00833° grid; aggregated to municipality | Only the tiles covering Brazil are decoded; mean of the cells whose centre falls inside the municipality (nearest cell for 2); mean of the years of each census year (2022 = 2018–2020, no later file) | Nodata −999 and NaN; the 2011 file has ~45% of the values ≥ 5 ppb rounded to whole numbers (< 0.1 ppb effect on the 2008–2012 mean). Municipal area means dilute urban peaks in very large municipalities (Manaus 1.5 ppb) |
| **IBGE** mesh metadata API v3 (`malhas/paises/BR/metadados?intrarregiao=municipio`) | Official territorial area of each municipality (km²) | Current division → same | Municipality | Rules `download_municipality_area`, `municipality_area` → `data/municipality_area.tsv` (official area, mesh area, ratio) | Denominator of every per-km² variable (population density, fire hotspots, pesticide establishments); mesh/official median 1.003, 17 municipalities off by more than 20% |
| **IBGE** localities API v1 (`localidades/municipios`) | Municipality names | Current division → same | Municipality | Rules `download_municipality_names`, `municipality_names` → `data/municipality_names.tsv` (mun, municipality, uf, state, region) | Labels only (maps data workbook); 510183 Boa Esperança do Norte (installed after the mesh) dropped |
| **INPE BDQueimadas**, active-fire hotspots of the reference satellite (AQUA afternoon), annual CSV | Hotspot location and date (no municipality code) | 2003–2025 → 2008–2012, 2020–2024 | Point | Placed in municipalities by point-in-polygon on the IBGE mesh (99.99% inside; state equal to INPE's in 99.9%); mean annual hotspots per 100 km² per census-year window | 2000 empty: the reference-satellite series starts in 2003; hotspots count fire detections, not burned area |
| **Atlas Digital de Desastres no Brasil** (MIDR/Sedec, S2iD), consolidated CSV of 2026-08-06 | Disaster records (type, group, date) and human damage (dead, injured, homeless, displaced) | 1991–2025 → 1998–2002, 2008–2012, 2020–2024 | Municipality | Records per group (drought; hydrological; meteorological) and people homeless or displaced per 1,000 inhabitants, mean per year of each census-year window | Records rise with better reporting (403 in 1991, 5,020 in 2022; S2iD from 2012): levels are not comparable between census years |
| **MapBiomas** Collection 11 | Land cover area by class × biome | Annual series 1985–2025 → 2000, 2010, 2022 | Municipality | Share of mapped area (class 0 excluded); classes grouped into agriculture, soybean, sugar cane, pasture, natural forest and savanna, urban area, mining | CC BY 4.0; 2 codes outside the IBGE mesh dropped; no row for Fernando de Noronha |
| **BR-DWGD** Brazilian Daily Weather Gridded Data v3.2.4 (Xavier et al., UFES/UTexas), monthly files on the authors' Google Drive | Mean temperature ((Tmax + Tmin)/2), mean daily maximum and minimum temperature, annual temperature range (warmest minus coldest month), relative humidity, global solar radiation, rainfall, dry months (rainfall < 60 mm) | Monthly 0.1° grid, 1961–2025 → 1998–2002, 2008–2012, 2020–2024 and the 1991–2020 normal (physical layer) | 0.1° grid; aggregated to municipality | Area-weighted zonal mean (each cell split into 10 × 10 sub-points; nearest valid cell for 3 tiny municipalities); annual day-weighted means (rainfall: annual total / days); mean of the years within ±2 of the census year; normal = mean of the annual values 1991–2020 | Same source for every census year (the INMET automatic stations, used by the cancer project for 2023–2025, are sparse before ~2006). Agrees with the INMET-station interpolation for 2023–2024 (Spearman 0.86 rainfall to 0.95 temperature); (Tmax + Tmin)/2 is ~1.2 °C above the mean of hourly readings |
| **BR-DWGD** monthly rainfall and reference evapotranspiration (ETo), same files | Climatic water balance (rainfall − ETo × days) | 1961–2025 → 1989–2025 (reference 1991–2020) | Municipality (area mean of the 0.1° cells) | SPEI-12 (Vicente-Serrano et al. 2010) with the generalized logistic fitted by unbiased L-moments, as the R package SPEI; annual mean SPEI and months with SPEI ≤ −1.5, means of each census-year window | Calibration check: over 1991–2020 mean 0.00, SD 0.98, 6.7% of months ≤ −1.5 (expected 6.7%) |
| **BR-DWGD** daily maximum temperature, Google Drive zip of the daily NetCDF files (7.7 GB, `pr_Tmax_Tmin_NetCDF_Files.zip`) | Hot days | Daily 0.1° grid, 1961–2025 → 1991–2024 | Municipality (area-mean daily series) | TX90p = days above the calendar-day 90th percentile of 1991–2020 (5-day window, no in-base bootstrap); days with Tmax > 35 °C; means of each census-year window | Normal-period check: mean TX90p 36.3 days/yr (expected 36.5). Where day-to-day variability is low (Northeast coast, Pará) TX90p reacts strongly to warming and to breaks in the station input |
| **WorldClim 2.1 elevation**, 30 arc-seconds (Fick & Hijmans 2017; SRTM-derived), [geodata.ucdavis.edu](https://geodata.ucdavis.edu/climate/worldclim/2_1/base/wc2.1_30s_elev.zip) | Altitude (m) | Static | ~0.9 km grid; aggregated to municipality | Mean, SD, minimum and maximum of the cells whose centre is inside the municipality polygon (all 5,570 have cells; median 515) | Checked against the altitude of 338 INMET automatic stations (value of the cell at the station): Spearman 0.995, mean absolute difference 13 m |
| **IBGE** state and region codes | State code, abbreviation, name, region | — | State | Written by hand (`data/uf_regions.tsv`) | Region of residence = first digit of the state code |

### Methods of the exposome

- **Grids to municipalities.** Gridded sources are averaged over each municipality polygon of the IBGE mesh:
  - BR-DWGD climate: area-weighted zonal mean, each 0.1° cell split into 10 × 10 sub-points;
  - PM2.5, NO2 and altitude: mean of the cells whose centre is inside;
  - fire hotspots: points placed by point-in-polygon;
  - municipalities too small to contain a cell take the nearest cell.

  A census-year value is the mean of the years of its window.
- **Census-year definitions.** 2000 and 2010 socioeconomic variables come from the Atlas of Human Development;
  2022 comes from the closest Census 2022 table. Differences in definition (poverty line, formal work, garbage
  collection, 14+ vs 18+ for occupation) are recorded per variable and year in the dictionary, not harmonised away.
- **Rates and densities.** Population denominators are POPSVS of the census year (or person-years of the window);
  densities use the official IBGE area.
- **SPEI and heat.** SPEI-12 is computed from the BR-DWGD water balance, with the generalized logistic distribution
  fitted by unbiased L-moments. TX90p is the number of days above the calendar-day 90th percentile of 1991–2020.
- **Correlations.** Spearman ρ, pairwise complete. Dutilleul's modified t test uses an effective sample size from
  Moran's I of the ranks in 20 equal-frequency distance classes; Benjamini–Hochberg is applied over the mapped
  pairs of each year.
- **MFA.** Variables enter as weighted mid-percentile ranks, and municipalities are weighted by the square root of
  population. Each group is weighted by 1 / its first eigenvalue. Missing values (< 0.3%) are imputed by iterative
  PCA. Brown race enters as a supplementary variable (it is almost the complement of the other race shares). The
  between-states part uses state means, the within-states part the deviations from them, with the same column
  weights. Signs follow the 2010 total analysis.

Environments, each with a `*.linux-64.pin.txt` lock file:

- `envs/timeseries.yaml`: pandas, SciPy and statsmodels (layers, models);
- `envs/report.yaml`: figures and report;
- `envs/spatial.yaml`: h5py, NetCDF grids;
- `envs/raster.yaml`: GeoTIFF grids;
- `envs/dbc.yaml`: DATASUS `.dbc` files;
- `envs/excel.yaml`: openpyxl;
- `envs/inla.yaml`: R-INLA, with its post-deploy install script.

## Reports

`reports/report.html` (rule `report`, `scripts/report/report.py`, built with the shared `scripts/html_report.py`)
explains the workflow from the data sources to the outcome models. It includes the figures, with the plotting code
behind "Show code", and computes every number from the tables. It embeds copies of the figures reduced to 2,000
pixels; the 300 dpi PNGs stay in `plots/`. While the analyses are being explored it is not rebuilt automatically
(`snakemake --use-conda reports/report.html` rebuilds it). It is published with GitHub Pages:
<https://arlindomatias.github.io/brazil-exposome/reports/report.html>.

## Layout

- `Snakefile`, `config.yaml` (every dataset-specific setting), `envs/` (pinned conda environments), `reports/`,
  `scripts/<role>/` (all scripts, grouped by role, dataset-agnostic), `cache/` (API downloads, not versioned),
  `logs/`.
- `data/`, `results/`, `plots/`: the **exposome** at the folder roots (layers, long table, dictionary, maps,
  correlations, MFA, pyramids), plus shared inputs (municipal geography, population and SIM deaths by municipality
  × sex × age × cause, `population_uf_sex_age_projection.tsv` (IBGE projections by state, to 90+),
  `standard_population_segi.tsv`, `life_expectancy_municipality.tsv` from the Atlas DH 2000/2010).
- `<folder>/neurodegenerative_diseases/` (deaths and SUS admissions): the outcome
  group. Each future group gets its own sub-folder; logs follow the same layout. Per-year SIH tables
  (`data/sih_admissions/<year>.tsv.gz`) are git-ignored and rebuilt from `$DATA`.
- `data/cancer/`: ready-to-use tables of the archived cancer project:
  - `municipality_certificate_indicators.tsv`: % of cancer deaths in hospital and with an unspecified site,
    2015–2024;
  - `painel_cases.tsv` and `painel_cases_month.tsv`: Painel-Oncologia SUS cases;
  - `icd10_cancer_sites.tsv`: names of the ICD-10 C00–C97 categories;
  - `municipality_site_observed_expected.tsv` and `change_observed_expected.tsv`: observed and expected deaths per
    site and municipality;
  - `deaths_year_sex_age_site.tsv`: cancer deaths by year × sex × 5-year age × site, 1996–2024.
- Raw sources stay in `$DATA` and are read only by the build rules. Analyses read the tables in `data/` and
  `results/`. Large analysis copies (`data/**/*.tsv.gz`) are git-ignored and rebuilt by Snakemake from `$DATA`.

## Running

```bash
conda activate genomic-variants      # Snakemake 9
snakemake -n --use-conda             # dry-run
snakemake --use-conda --cores 2      # builds the exposome and outcome tables and figures
snakemake --use-conda reports/report.html   # rebuilds the report (not part of the default target)
```

`$DATA` must point to the folder that holds the raw sources, one sub-folder per dataset (`dataset` keys of
`config.yaml`): `datasus_sim/`, `datasus_pop/`, `datasus_cnes/`, `datasus_sia_tabnet/`, `datasus_pni/`,
`datasus_sisvan/`, `datasus_sinan/`, `acag_pm25/`, `anenberg_no2/`, `inpe_queimadas/`, `mapbiomas/`, `br_dwgd/`,
`worldclim/`, `ibge_censo_agro/`, `ibge_census_race/`, `sisagua/`, `atlas_desastres/`,
`ibge_projecao_populacao/`, `datasus_sih/`.
Most are filled by the download rules. The Anenberg NO2 GeoTIFFs (`anenberg_no2/`) were downloaded by hand because
the site refuses automated downloads. The POPSVS zips were downloaded by hand once (`datasus_pop/POPSVS/`).

Settings changed in `config.yaml` are not tracked by Snakemake: rebuild the affected rules with
`snakemake --use-conda <targets> --forcerun <rules>`.

## Archived: cancer mortality (proof of concept)

Cancer mortality (DATASUS SIM, underlying cause C00–C97, 1996–2024) was the first outcome. It was used to develop
the atlas methods:

- descriptive epidemiology: age-standardised rates (Segi–Doll) and joinpoint trends, STL seasonality by region with
  climate, age-specific trends and age–period–cohort models, rates by municipal income, immediate cause of death;
- SUS cases (Painel-Oncologia): mortality-to-case ratios, time to treatment, stage;
- the exposome toolkit: SMR maps, a negative binomial ExWAS and a spatial BYM2 ExWAS (R-INLA), quantile
  g-computation, BKMR, non-linear exposure–response, replication across regions, variance explained, and shared
  exposures between sites.

The main reading was that municipal socioeconomic gradients in cancer mortality largely reflect access and
registration (the income rate ratio between the richest and poorest fifth fell from 3.97 in 2000 to 1.27 in 2024).

It was archived on 2026-12-05. Its ready-to-use tables are in `data/cancer/`. The full project is in the git
history:

- configuration, scripts' outputs, figures and environments at commit 5b7073a;
- the Snakefile at commit 1b7d09e;
- the full description (data acquisition, every rule and method) in
  [the README of commit 861fe36](https://github.com/arlindomatias/brazil-exposome/blob/861fe36/README.md).

To rerun it, restore `cancer/` from 5b7073a and `cancer/Snakefile` from 1b7d09e, and run Snakemake from `cancer/`.
It starts from a SQLite database of the cancer deaths built once by hand (`scripts/sim/sim_to_sqlite.py`).

Sources used only by the cancer project:

| Platform / database | Variables obtained | Period (available → used) | Granularity | Processing / cleaning | Comments |
|---|---|---|---|---|---|
| **DATASUS SIM**, national files `DORES/DOBR*.dbc` (Ministry of Health) | Cancer deaths (underlying cause ICD-10 C00–C97): date of death and birth, underlying cause, certificate lines A–D and II, age, sex, race/colour, marital status, schooling, occupation, municipality of residence and of death, place of death, medical assistance, autopsy, certifier | 1996–2024 consolidated → 1996–2024 (rates 2000–2024) | Individual death records; aggregated to Brazil, region, state and municipality of residence | `.dbc` decompressed with `pyreaddbc`, fields kept as text, deleted records dropped, filter `CAUSABAS` starting with `C`, 20 of 87 columns, one SQLite table (done once by hand, `scripts/sim/sim_to_sqlite.py`). In the rules: age decoded from `IDADE`, unknown age/sex dropped and counted, 95 deaths with an incomplete date have no month, municipality codes matched on the first 6 digits | Final underlying cause, not the one before investigation. Fill rate of several fields grows over time (race/colour 4% → 99%, certificate lines empty in 1996). Preliminary 2025–2026 data not used. Neurodegenerative outcomes (2000–2019) read the same files again for all causes: underlying cause by municipality × sex × age, and any mention on the certificate (underlying cause + lines A–D and II) for non-Alzheimer dementia |
| **DATASUS SIM**, same files, all causes | Deaths of all causes and of cancer by month of death and state of residence | 1996–2024 → 1996–2024 | State × month | Counted once by hand (`scripts/sim/sim_all_causes.py`); cancer counts checked equal to the database for every year × state | Denominator of the cancer share of all deaths |
| **DATASUS SIM** (derived) | % of cancer deaths in hospital; % with unspecified primary site (C76–C80) | 2015–2024 → 2015–2024 | Municipality | Pooled over the period; deaths with a state-level or unknown municipality code dropped (469) | Indicators of access to care and registration quality, used as adjustment variables |
| **DATASUS Painel-Oncologia** | SUS cancer cases: ICD-10, dates of diagnosis and first treatment, first treatment type, stage at chemotherapy/radiotherapy, age, sex, municipality of residence | 2013–2026 (files revised monthly) → 2019–2023 (STL also 2013–2017) | Individual records; aggregated to region × sex × age group × site | Only aggregated counts leave `$DATA` (files hold birth dates); "all cancers" excludes C44 | SUS only (no private care); pathology of every site recorded only from May 2018; treatment linked months after diagnosis |
| **INMET** climatological normals | Monthly mean temperature, relative humidity, sunshine hours, rainfall | 1991–2020 normals → same | Station; averaged per state, states weighted by population into regions | Sunshine and rainfall divided by days in month | Normals have no station coordinates; some states lack a station for some variables |
| **INMET** automatic stations | Hourly temperature, relative humidity, global solar radiation, rainfall | 2000 onwards → 2023–2025 | Station; interpolated to municipalities (inverse distance, 6 nearest) | Completeness rules per station (config); spatial outlier check for radiation (10 faulty sensors excluded); night radiation blank | Automatic stations have no sunshine hours (radiation used instead); nearest station up to ~970 km away in the Amazon |
| **WHO ICD-10** | Short English names of the 3-character categories C00–C97 | — | — | Written by hand (`data/icd10_cancer_sites.tsv`); checked to cover every code in the database | Sites are 3-character categories, not grouped |

## License

MIT (code). DATASUS and IBGE data are public and subject to their terms of use. SatPM PM2.5 and MapBiomas
data are CC BY 4.0; each source keeps its own terms.
