# Brazil exposome atlas

An open, reproducible **atlas of the exposome of Brazil's 5,570 municipalities**, built only from public data, for
researchers who want to study how where people live (socioeconomic conditions, urbanisation, housing, occupation,
air pollution, land use, climate, access to care) relates to health. Public Brazilian health information systems
(DATASUS) record deaths, hospitalisations, births and notifiable diseases for every municipality, so the same
exposome can be linked to many health outcomes.

**Cancer mortality is the proof of concept.** It was the first outcome studied (DATASUS SIM, 1996–2024) and is used
to develop and test the atlas: harmonising the sources to one municipal key, building the exposome matrix, and
running the statistical toolkit (exposome-wide association, spatial models, mixtures, non-linearity, replication,
variance explained). Most cancer analyses are done (a few remain, see the roadmap); other outcomes are planned.

The repository has one Snakemake workflow at the root: the **exposome** (outcome-agnostic municipal layers, at the
root of `data/`, `results/` and `plots/`) and the **outcomes**, each group in its own sub-folder
(`data/neurodegenerative_diseases/`, `results/neurodegenerative_diseases/`, `plots/neurodegenerative_diseases/`). The
**cancer** proof of concept was archived on 2026-12-05: its ready-to-use tables are kept in [`data/cancer/`](data/cancer/)
(see Layout); its configuration, results, figures and environments are in the git history (last full version in
commit 5b7073a, Snakefile in 1b7d09e). The sections "How the input database was obtained", "Deaths of all causes",
"Population", "SUS cancer cases", "Municipal income", "Air pollution and land use", "Proof of concept" and "Methods"
describe that cancer project and its paths (relative to the former `cancer/` folder).

## The atlas

### Aims

1. **Exposome layers**: one table per municipality and period for every exposure domain, with documented sources,
   units, coverage and processing, ready to join to any municipal health outcome.
2. **Outcome layers**: municipal counts, expected counts (age–sex standardised) and SMRs for health outcomes from
   DATASUS, starting with cancer mortality.
3. **Exposome–outcome associations**: the same analysis toolkit applied to every outcome, so results are comparable
   across diseases.
4. **Open access**: every table versioned in this repository (`data/`, `results/`), a data model
   (cancer project: `docs/database.dbml`, in the git history at 5b7073a), and a published report.

### Unit and key

The unit is the **municipality** (current IBGE division, 5,570 municipalities, boundaries from the IBGE mesh API).
Tables are joined on the **6-digit IBGE code** (`mun`), the format used by DATASUS (7-digit codes are cut to 6);
states (`uf`, 2 digits) and regions come from [`data/uf_regions.tsv`](data/uf_regions.tsv). Coordinates,
area and the neighbour graph for spatial models are in [`data/municipality_coordinates.tsv`](data/municipality_coordinates.tsv)
and [`data/municipality_neighbours.tsv`](data/municipality_neighbours.tsv). Reference years are the **census years
2000, 2010 and 2022**; sources without a census-year value use a window around it (± 2 years for PM2.5 and climate)
or the nearest survey (Censo Agro 2006 → 2010, 2017 → 2022; CNES July of 2010 and 2022).

### Exposome layers

The exposome is built by the root workflow as **one table per layer** (`results/layer_<layer>.tsv`: `mun`, `year`,
one column per variable, with a `_variables.tsv` dictionary per layer) and assembled into:

- [`results/exposome_long.tsv`](results/exposome_long.tsv): every value as `mun`, `year`, `variable`, `value`
  (non-missing values only; time-invariant variables repeated in every census year);
- [`results/exposome_dictionary.tsv`](results/exposome_dictionary.tsv): one row per variable (layer, domain, label,
  unit, whether it changes over time, census years with data, municipalities per year, source and notes per year);
- [`results/exposome_dictionary_years.tsv`](results/exposome_dictionary_years.tsv): variable × year statistics
  (n, missing, mean, SD, P5, median, P95, Spearman with the previous census year).

| Layer | Domains | Variables | Source | Census years |
|---|---|---|---|---|
| `physical` | Geography, Climate | Latitude, longitude, mean altitude, relief (altitude SD); mean, maximum and minimum temperature, annual temperature range, humidity, solar radiation, rainfall, dry months (census-year window and 1991–2020 normal) | IBGE mesh; WorldClim 2.1; BR-DWGD | 2000, 2010, 2022 (geography and normals time-invariant) |
| `socioeconomic` | Socioeconomic, Urbanisation, Housing, Occupation, Demography | Income per capita, Gini, poverty, illiteracy, primary and higher education, formal work; urban population, population density; water and sewage, crowding, garbage collection; agriculture, mining, manufacturing work; % aged 65+, dependency ratio, sex ratio | Atlas DH (2000, 2010); Census 2022 (SIDRA); POPSVS | 2000, 2010, 2022 (Gini, urban population, joint water and sewage: 2000, 2010) |
| `ethnicity` | Ethnicity | % white, black, brown, Asian-descendant, indigenous (IBGE colour or race) | Censuses (SIDRA) | 2000, 2010, 2022 |
| `ivs` | Social vulnerability | Social Vulnerability Index and its 3 dimensions | IPEA Atlas da Vulnerabilidade Social | 2000, 2010 |
| `ibp` | Social vulnerability | Brazilian Deprivation Index | CIDACS/Fiocruz | 2010 |
| `health_supply` | Health-care supply | Hospital and SUS beds, ICU beds, doctors, nurses, CT, MRI, mammographs, Family Health Strategy coverage; distance to ICU, CT and oncology centre; SUS mammograms and Pap smears per woman of the target age; infant vaccination coverage | DATASUS CNES (July); SIA via TabNet; SI-PNI | 2010, 2022 (vaccination 2010 only) |
| `nutrition` | Nutrition | Obesity (BMI ≥ 30) among adults 20–59 assessed in SISVAN; SISVAN coverage of adults | SISVAN (OpenDataSUS) | 2010, 2022 |
| `environment` | Air pollution, Land use | PM2.5, NO2, fire hotspots (2010, 2022); agriculture, soybean, sugar cane, pasture, natural forest and savanna, urban area, mining area | ACAG/WashU SatPM; Anenberg et al. NO2; INPE BDQueimadas; MapBiomas Collection 11 | 2000, 2010, 2022 |
| `pesticides` | Pesticides | % of farm establishments that used pesticides, density per 100 km²; confirmed agricultural and all pesticide poisonings per 100,000 | IBGE Censo Agropecuário 2006, 2017; SINAN | 2010, 2022 |
| `hazards` | Disasters, Drought, Heat | Drought, hydrological and meteorological disaster records per year; people homeless or displaced per 1,000; SPEI-12 and months in severe drought; hot days (TX90p, Tmax > 35 °C) | Atlas Digital de Desastres (S2iD); BR-DWGD | 2000, 2010, 2022 |

SISAGUA drinking-water pesticide results were evaluated and **not used** (most "detections" are laboratory
reporting artefacts; see `results/pesticide_sources_comparison.tsv`); SISAGUA nitrate is undecided. The cancer proof
of concept used its own frozen matrix (`cancer/results/exposome_matrix.tsv`, in the git history at 5b7073a,
reference year 2000) and its outcome-specific certificate indicators (% of cancer deaths in hospital, % with
unspecified site; kept in [`data/cancer/municipality_certificate_indicators.tsv`](data/cancer/municipality_certificate_indicators.tsv)),
which are adjustment variables, not exposome layers.


Analysis copies of the outcome denominators and numerators are built in `data/` (git-ignored, rebuilt from `$DATA`):
population by municipality × year × sex × 5-year age group (POPSVS 2000–2024) and SIM deaths by municipality × year
× sex × 5-year age group × 3-character ICD-10 cause (1996–2024).

### Outcome layers

| Outcome | Source | Status |
|---|---|---|
| Cancer mortality (ICD-10 C00–C97, 11 sites) | DATASUS SIM 1996–2024 | **Done (proof of concept)**, below |
| SUS cancer cases, time to treatment, stage | DATASUS Painel-Oncologia 2013–2026 | Done at region level |
| Neurodegenerative mortality: dementia and Alzheimer (G30) and Parkinson (G20) as underlying cause; non-Alzheimer dementia (F01–F03, G31.0/.1/.8) on any line of the certificate, deaths with G30/F00 left out | DATASUS SIM (underlying and multiple causes) | Done: SMR per municipality for 2000–2004, 2005–2014 and 2015–2019 (before the COVID-19 surge); change (2000–2010 → 2015–2024) and annual-trend (2000–2024) ExWAS with the 2000 and 2010 exposome |
| Deaths of all causes and by cause group (communicable, non-communicable, external, ill-defined) | DATASUS SIM | Planned (all causes already counted by state × month) |
| Hospitalisations by cause | DATASUS SIH/SUS | Planned |
| Birth outcomes (low birth weight, preterm birth, congenital anomalies) | DATASUS SINASC | Planned |
| Notifiable diseases (e.g. dengue, tuberculosis, leprosy, poisoning) | DATASUS SINAN | Planned |

### Roadmap

1. Finish the cancer proof of concept: change design (change in SMR vs change in exposures 2000 → 2010),
   sex-stratified and 2010-exposure ExWAS, exposome burden score, machine-learning comparison.
2. Add the planned exposome layers (done 2026-12-05: health care supply, pesticides, IVS, IBP, physical,
   demography, ethnicity; still planned: see Exposome layers).
3. Generalise the outcome pipeline (counts, expected counts, SMR, ExWAS) so a new outcome is a configuration
   entry, not new code, and add all-cause and cause-group mortality, then SIH, SINASC and SINAN outcomes.
4. Publish the atlas: report on GitHub Pages and a data dictionary for every versioned table.

## Data

### Sources at a glance

"Period" gives the years the source offers and, after the arrow, the years used. Heavy raw files live under
`$DATA/<dataset>/` and API downloads under `cache/`; neither is versioned. Details for each source follow
the table.

| Platform / database | Variables obtained | Period (available → used) | Granularity | Processing / cleaning | Comments |
|---|---|---|---|---|---|
| **DATASUS SIM**, national files `DORES/DOBR*.dbc` (Ministry of Health) | Cancer deaths (underlying cause ICD-10 C00–C97): date of death and birth, underlying cause, certificate lines A–D and II, age, sex, race/colour, marital status, schooling, occupation, municipality of residence and of death, place of death, medical assistance, autopsy, certifier | 1996–2024 consolidated → 1996–2024 (rates 2000–2024) | Individual death records; aggregated to Brazil, region, state and municipality of residence | `.dbc` decompressed with `pyreaddbc`, fields kept as text, deleted records dropped, filter `CAUSABAS` starting with `C`, 20 of 87 columns, one SQLite table (done once by hand, `scripts/sim/sim_to_sqlite.py`). In the rules: age decoded from `IDADE`, unknown age/sex dropped and counted, 95 deaths with an incomplete date have no month, municipality codes matched on the first 6 digits | Final underlying cause, not the one before investigation. Fill rate of several fields grows over time (race/colour 4% → 99%, certificate lines empty in 1996). Preliminary 2025–2026 data not used. Neurodegenerative outcomes (2000–2019) read the same files again for all causes: underlying cause by municipality × sex × age, and any mention on the certificate (underlying cause + lines A–D and II) for non-Alzheimer dementia |
| **DATASUS SIM**, same files, all causes | Deaths of all causes and of cancer by month of death and state of residence | 1996–2024 → 1996–2024 | State × month | Counted once by hand (`scripts/sim/sim_all_causes.py`); cancer counts checked equal to the database for every year × state | Denominator of the cancer share of all deaths |
| **DATASUS SIM**, same files, all causes (root atlas) | Deaths by year × municipality of residence × sex × 5-year age group × underlying cause (3-character ICD-10) | 1996–2024 → 1996–2024 | Municipality | Rules `sim_deaths_year` + `sim_deaths` → `data/deaths_municipality_sex_age_cause.tsv.gz` (git-ignored, 67 MB); only CODMUNRES, SEXO, IDADE, CAUSABAS read; Rio de Janeiro administrative regions 3345xx (1996–1998) recoded to 330455; unknown sex = 0, unknown age = empty | 34,277,407 deaths (equal to the all-causes table); codes outside the mesh kept (mostly "municipality unknown" xx0000: 0.9% in 1996, 0.15% in 2024) |
| **DATASUS SIM** (derived) | % of cancer deaths in hospital; % with unspecified primary site (C76–C80) | 2015–2024 → 2015–2024 | Municipality | Pooled over the period; deaths with a state-level or unknown municipality code dropped (469) | Indicators of access to care and registration quality, used as adjustment variables |
| **DATASUS POPSVS** (Ministry of Health / IBGE estimates) | Resident population by sex and single year of age (0–79, 80+) | 2000–2024 → 2000–2024 | Municipality | Read from the zip files; aggregated to state × sex × age and to 5-year age groups; root exposome: municipal population density, % aged 65+, dependency ratio and sex ratio for 2000, 2010, 2022; analysis copy `data/population_municipality_sex_age.tsv.gz` (municipality × year × sex × 5-year group, 2000–2024; git-ignored, 20 MB) | Starts in 2000, so rates cover 2000–2024; the older 1990s estimates use another method and were not joined |
| **Segi–Doll world standard population** | Age weights for direct standardisation | Fixed | — | 85+ merged into 80+ (POPSVS stops at 80+) | `data/standard_population_segi.tsv` |
| **DATASUS Painel-Oncologia** | SUS cancer cases: ICD-10, dates of diagnosis and first treatment, first treatment type, stage at chemotherapy/radiotherapy, age, sex, municipality of residence | 2013–2026 (files revised monthly) → 2019–2023 (STL also 2013–2017) | Individual records; aggregated to region × sex × age group × site | Only aggregated counts leave `$DATA` (files hold birth dates); "all cancers" excludes C44 | SUS only (no private care); pathology of every site recorded only from May 2018; treatment linked months after diagnosis |
| **Atlas do Desenvolvimento Humano** (PNUD/IPEA/FJP), via **Ipeadata** API | Income per capita, Gini, poverty, illiteracy, primary and higher education, formal work, urban population, inadequate water/sewage, crowding, garbage collection, employment in agriculture/manufacturing/mining, life expectancy | Census years 1991, 2000, 2010 → 2000 and 2010 (root exposome, socioeconomic layer, 15 series); 2000 (cancer exposome, income) and 2000/2010 (cancer, life expectancy) | Municipality | JSON series parsed; ratios computed where needed (urban population = urban / total) | 6 municipalities created after 2000 have no value. No municipal update from the 2022 census: 2022 comes from the Census 2022 SIDRA tables (next row). Life expectancy is not part of the root exposome (an outcome) |
| **IPEA Atlas da Vulnerabilidade Social** (IVS), full municipal database downloaded by hand from [ivs.ipea.gov.br](https://ivs.ipea.gov.br/) ("Base de dados e shapes") | Social Vulnerability Index (IVS) and its three dimensions: urban infrastructure, human capital, income and work | Census years 2000 and 2010 → 2000, 2010 (root exposome) | Municipality (5,565) | Streaming read of the .xlsx inside the zip (cells placed by their reference; decimal comma or point; "-" = missing); rows of the municipal level with the totals of colour, sex and urban/rural | No municipal IVS for 2022 (the 2022 IVS uses the PNAD Contínua: states and metropolitan regions). Built from the same census data as the Atlas DH variables: illiteracy, inadequate water/sewage and crowding are identical to the socioeconomic layer (checked) |
| **CIDACS/Fiocruz Brazilian Deprivation Index (IBP)**, municipal file downloaded by hand after the CIDACS form | IBP score (higher = more deprived; income below 1/2 minimum wage, illiteracy, inadequate housing), decile, quintile | Census 2010 → 2010 | Municipality (5,565) | Score kept as published | Strongly overlaps the socioeconomic layer and the IVS (Spearman 2010: poverty +0.95, illiteracy +0.93, income −0.94, IVS +0.90) |
| **DATASUS CNES** (Cadastro Nacional de Estabelecimentos de Saúde), public FTP `dissemin/publicos/CNES/200508_/Dados/` | Hospital and SUS beds (LT), ICU beds (LT), doctors and nurses (PF), Family Health Strategy teams (EP), CT/MRI scanners and mammographs (EQ), CACON/UNACON oncology habilitations (HB) | August 2005 → July 2010 and July 2022 (census reference month; 2000 empty) | Establishment → municipality where it is located (5,570; DF administrative regions merged into Brasília) | .dbc per type × state read with pyreaddbc; active teams and habilitations of the month; distinct professionals per municipality; rates on the POPSVS population of the year; ESF coverage = teams × 3,450 / population (capped at 100%); great-circle distance between centroids to the nearest municipality with ICU beds, a CT scanner, an oncology centre | Only aggregate counts are kept (the PF files hold names and registration numbers and stay in `$DATA`). Supply where the service is, not where residents use it |
| **DATASUS SIA/SUS** via TabNet, "Produção Ambulatorial do SUS por local de residência" (`sia/cnv/qbbr.def`) | Approved SUS mammograms (0204030030, 0204030188) of women 50–69 and cervical cytology (0203010019, 0203010086) of women 25–64 | January 2008 → 2008–2012 and 2020–2024 (processing year; 2000 empty) | Municipality of residence | One TabNet query per exam × year (12 monthly files); per woman of the target age per year (POPSVS), mean of the window | SUS only; repeated exams count again; ratios, not the share of women screened |
| **DATASUS SI-PNI** coverage files `PNI/DADOS/CPNIBR<yy>.DBF` | Doses applied and target population: hepatitis B, polio, DTP/Hib (dose 3, < 1 year), rotavirus (dose 2), MMR (dose 1, 1 year) | 1994–2019 → 2008–2012 (2010 only; 2022 empty) | Municipality of vaccination (DF administrative regions merged into Brasília) | Per vaccine doses / target population over the window; mean of the 5 coverages | Official coverage definition (place of vaccination, can exceed 100%); BCG left out (given in maternity hospitals) |
| **SISVAN** nutritional-status records, OpenDataSUS S3 `SISVAN/estado_nutricional/sisvan_estado_nutricional_<year>.zip` | Weight, height, BMI and nutritional classification per assessment | 2008–2023 → 2010 and 2022 (census years; 1.2 and 3.9 GB zips, 14 M and 46 M rows) | Person (pseudonymised) → municipality of the assessment | Adults 20–59, pregnant women and BMI outside [10, 70) excluded; last assessment per person and year; obesity = BMI ≥ 30 (agrees with the SISVAN class); coverage = adults assessed / POPSVS 20–59; prevalence empty when < 30 adults assessed | Only municipal counts are kept. Describes primary-care users and cash-transfer families (coverage 5.6% of adults in 2010, 17.1% in 2022, when e-SUS APS records joined), not all adults |
| **IBGE Censo Agropecuário** 2006 and 2017 (SIDRA tables 1459 and 6851) | Farm establishments, total and that used pesticides in the reference year | 2006 → census year 2010, 2017 → 2022 (2000 empty) | Municipality (5,548 in 2006, 5,563 in 2017) | SIDRA API; "-" = 0; share of establishments that used pesticides and their density per 100 km² of municipal area | Use, not quantity: no municipal data on volume or active ingredient. Brazil 27.0% (2006) → 33.1% (2017) |
| **DATASUS SINAN**, exogenous intoxication notifications (IEXO), national files (finals to 2022, preliminary 2023–2024) | Confirmed intoxications by toxic agent and municipality of residence (only ID_MN_RESI, AGENTE_TOX, CLASSI_FIN, NU_ANO read) | 2007–2026 → 2008–2012, 2020–2024 | Municipality | Confirmed (CLASSI_FIN 1) agricultural pesticide poisonings (AGENTE_TOX 02) and all pesticides (02–05) per 100,000 person-years of each census-year window; DF administrative regions → 530010 | 2000 empty (starts 2007); notifications grew ~4× 2010 → 2022 (reporting), pesticide cases much less (agricultural 2,140 → 2,499) |
| **SISAGUA**, semestral control analyses (Ministry of Health open data; yearly CSV on the S3 bucket of the SUS open-data portal) | Pesticide (27 active ingredients) and nitrate analyses of treated drinking water by the water suppliers | 2014–2025 → 2020–2024 (around 2022) | Supply solution → municipality (DF regions merged into Brasília) | Raw-water intake excluded; every pesticide result kept and counted by kind (censored, numeric, numeric equal to the LD/LQ, in samples with ≥ 10 pesticides "quantified", above the VMP) | **Not used for pesticides** (decision 2026-12-05). 56% of municipalities monitored, mostly S/SE; 97% of the numeric pesticide results sit in samples with ≥ 10 pesticides quantified (banned organochlorines included) and 60% equal the lab limit: unreliable as detections. Compared with the Censo Agro in `results/pesticide_sources_comparison.tsv` |
| **IBGE SIDRA**, Census 2022 tables 10295, 10296, 10135, 10061, 10266, 9940, 9541, 6909, 7555, 10262 | 2022 counterparts of the Atlas variables: mean household income per capita, poverty (≤ 1/4 minimum wage or no income), illiteracy 15+, primary and higher education 25+, formal work (contributors to social security), crowding, garbage collection, employment in agriculture/mining/manufacturing; plus water not from the general network and inadequate sewage | 2022 → 2022 | Municipality | One API query per variable (config `socioeconomic.variables`); value or 100 × sum(numerator categories) / sum(denominator categories); SIDRA "-" = 0, "X"/".."/"..." = missing; income deflated to R$ of August 2010 by the IPCA | Sample results (2025). Definitions differ from the Atlas for poverty, formal work (14+), garbage collection (all households) and the occupation shares (14+ instead of 18+): see `results/layer_socioeconomic_variables.tsv`. No municipal Gini or urban population: empty in 2022. The cancer project used table 10295 (mean and median, nominal R$) for income |
| **IBGE SIDRA**, IPCA table 1737 | IPCA price index (variable 2266) | 1979–present → August 2010 and July 2022 | Brazil | Ratio of the two months = income deflator (0.4854) | Converts Census 2022 income to the Atlas DH unit (R$ of August 2010) |
| **IBGE SIDRA**, census colour or race tables 136 (2000) and 9605 (2010, 2022) | Resident population by colour or race (white, black, brown, Asian-descendant, indigenous; self-declared) | 1991–2022 → 2000, 2010, 2022 | Municipality | Share of each category in the total resident population (total includes the undeclared); 2000 sample-expanded (sample question), 2010 and 2022 universe (table 136 has the 2010 sample, up to 12 points different in small municipalities: not used) | Asian-descendant share overcounted in 2010 (medians ~10 times 2000 and 2022 in every region): noted in the dictionary; only the 5 IBGE categories (no quilombola or the broader 2022 indigenous count) |
| **IBGE** mesh API v3 (malhas) | Municipal and state boundaries (current) | Current division (5,570 municipalities) → same | Municipality, state | Quality `minima`; area-weighted centroids of the outer rings; area with a cos-latitude approximation; queen-contiguity neighbour graph (2 islands linked to the nearest municipality) | Used for maps, coordinates, spatial models; centroid = geometric centre, not the municipal seat; its area is NOT used for densities (the `minima` mesh shrinks some small municipalities, e.g. Taboão da Serra 0.6 vs 20.4 km²) |
| **INMET** climatological normals | Monthly mean temperature, relative humidity, sunshine hours, rainfall | 1991–2020 normals → same | Station; averaged per state, states weighted by population into regions | Sunshine and rainfall divided by days in month | Normals have no station coordinates; some states lack a station for some variables |
| **INMET** automatic stations | Hourly temperature, relative humidity, global solar radiation, rainfall | 2000 onwards → 2023–2025 | Station; interpolated to municipalities (inverse distance, 6 nearest) | Completeness rules per station (config); spatial outlier check for radiation (10 faulty sensors excluded); night radiation blank | Automatic stations have no sunshine hours (radiation used instead); nearest station up to ~970 km away in the Amazon |
| **ACAG / WashU SatPM** V6.GL.03 | Annual mean surface PM2.5 (satellite-derived) | Annual 0.01° grid, 1998–2024 → 1998–2002, 2008–2012, 2020–2024 (root exposome; cancer: 1998–2002) | 0.01° grid; aggregated to municipality | Mean of the cells whose centre falls inside the municipality (nearest cell for 2 small islands); mean of the years within ±2 of the census year; normal = mean of the annual values 1991–2020 | CC BY 4.0 |
| **Surface NO2**, Anenberg et al. 2022 (Mohegh & Anenberg, figshare 12968114 v4), global 1 km GeoTIFFs; downloaded by hand (figshare refuses automated downloads) | Annual mean surface NO2 (ppb; satellite columns + land use, downscaled) | 1990, 1995, 2000, 2005–2020 → 2000, 2008–2012, 2018–2020 | 0.00833° grid; aggregated to municipality | Only the tiles covering Brazil are decoded; mean of the cells whose centre falls inside the municipality (nearest cell for 2); mean of the years of each census year (2022 = 2018–2020, no later file) | Nodata −999 and NaN; the 2011 file has ~45% of the values ≥ 5 ppb rounded to whole numbers (< 0.1 ppb effect on the 2008–2012 mean). Municipal area means dilute urban peaks in very large municipalities (Manaus 1.5 ppb) |
| **IBGE** mesh metadata API v3 (`malhas/paises/BR/metadados?intrarregiao=municipio`) | Official territorial area of each municipality (km²) | Current division → same | Municipality | Rules `download_municipality_area`, `municipality_area` → `data/municipality_area.tsv` (official area, mesh area, ratio) | Denominator of every per-km² variable (population density, fire hotspots, pesticide establishments); mesh/official median 1.003, 17 municipalities off by more than 20% |
| **IBGE** localities API v1 (`localidades/municipios`) | Municipality names | Current division → same | Municipality | Rules `download_municipality_names`, `municipality_names` → `data/municipality_names.tsv` (mun, municipality, uf, state, region) | Labels only (maps data workbook); 510183 Boa Esperança do Norte (installed after the mesh) dropped |
| **INPE BDQueimadas**, active-fire hotspots of the reference satellite (AQUA afternoon), annual CSV | Hotspot location and date (no municipality code) | 2003–2025 → 2008–2012, 2020–2024 | Point | Placed in municipalities by point-in-polygon on the IBGE mesh (99.99% inside; state equal to INPE's in 99.9%); mean annual hotspots per 100 km² per census-year window | 2000 empty: the reference-satellite series starts in 2003; hotspots count fire detections, not burned area |
| **Atlas Digital de Desastres no Brasil** (MIDR/Sedec, S2iD), consolidated CSV of 2026-08-06 | Disaster records (type, group, date) and human damage (dead, injured, homeless, displaced) | 1991–2025 → 1998–2002, 2008–2012, 2020–2024 | Municipality | Records per group (drought; hydrological; meteorological) and people homeless or displaced per 1,000 inhabitants, mean per year of each census-year window | Records rise with better reporting (403 in 1991, 5,020 in 2022; S2iD from 2012): levels are not comparable between census years |
| **MapBiomas** Collection 11 | Land cover area by class × biome | Annual series 1985–2025 → 2000, 2010, 2022 (root exposome; cancer: 2000, 2010) | Municipality | Share of mapped area (class 0 excluded); classes grouped into agriculture, soybean, sugar cane, pasture, natural forest and savanna, urban area, mining | CC BY 4.0; 2 codes outside the IBGE mesh dropped; no row for Fernando de Noronha |
| **BR-DWGD** Brazilian Daily Weather Gridded Data v3.2.4 (Xavier et al., UFES/UTexas), monthly files on the authors' Google Drive | Mean temperature ((Tmax + Tmin)/2), mean daily maximum and minimum temperature, annual temperature range (warmest minus coldest month), relative humidity, global solar radiation, rainfall, dry months (rainfall < 60 mm) | Monthly 0.1° grid, 1961–2025 → 1998–2002, 2008–2012, 2020–2024 and the 1991–2020 normal (root physical layer) | 0.1° grid; aggregated to municipality | Area-weighted zonal mean (each cell split into 10 × 10 sub-points; nearest valid cell for 3 tiny municipalities); annual day-weighted means (rainfall: annual total / days); mean of the years within ±2 of the census year; normal = mean of the annual values 1991–2020 | Same source for every census year (the INMET automatic stations, used by the cancer project for 2023–2025, are sparse before ~2006). Agrees with the INMET-station interpolation for 2023–2024 (Spearman 0.86 rainfall to 0.95 temperature); (Tmax + Tmin)/2 is ~1.2 °C above the mean of hourly readings |
| **BR-DWGD** monthly rainfall and reference evapotranspiration (ETo), same files | Climatic water balance (rainfall − ETo × days) | 1961–2025 → 1989–2025 (reference 1991–2020) | Municipality (area mean of the 0.1° cells) | SPEI-12 (Vicente-Serrano et al. 2010) with the generalized logistic fitted by unbiased L-moments, as the R package SPEI; annual mean SPEI and months with SPEI ≤ −1.5, means of each census-year window | Calibration check: over 1991–2020 mean 0.00, SD 0.98, 6.7% of months ≤ −1.5 (expected 6.7%) |
| **BR-DWGD** daily maximum temperature, Google Drive zip of the daily NetCDF files (7.7 GB, `pr_Tmax_Tmin_NetCDF_Files.zip`) | Hot days | Daily 0.1° grid, 1961–2025 → 1991–2024 | Municipality (area-mean daily series) | TX90p = days above the calendar-day 90th percentile of 1991–2020 (5-day window, no in-base bootstrap); days with Tmax > 35 °C; means of each census-year window | Normal-period check: mean TX90p 36.3 days/yr (expected 36.5). Where day-to-day variability is low (Northeast coast, Pará) TX90p reacts strongly to warming and to breaks in the station input |
| **WorldClim 2.1 elevation**, 30 arc-seconds (Fick & Hijmans 2017; SRTM-derived), [geodata.ucdavis.edu](https://geodata.ucdavis.edu/climate/worldclim/2_1/base/wc2.1_30s_elev.zip) | Altitude (m) | Static | ~0.9 km grid; aggregated to municipality | Mean, SD, minimum and maximum of the cells whose centre is inside the municipality polygon (all 5,570 have cells; median 515) | Checked against the altitude of 338 INMET automatic stations (value of the cell at the station): Spearman 0.995, mean absolute difference 13 m |
| **WHO ICD-10** | Short English names of the 3-character categories C00–C97 | — | — | Written by hand (`data/icd10_cancer_sites.tsv`); checked to cover every code in the database | Sites are 3-character categories, not grouped |
| **IBGE** state and region codes | State code, abbreviation, name, region | — | State | Written by hand (`data/uf_regions.tsv`) | Region of residence = first digit of the state code |

**DATASUS SIM.** Death certificate microdata for all of Brazil from the Mortality Information System (SIM)
of the Brazilian Ministry of Health: one record per death, with date, underlying cause (ICD-10), the
causes written on the certificate, demographics and place of residence and death.

### How the input database was obtained (done once, outside Snakemake)

The Snakemake workflow **starts from a local SQLite database** (`$DATA/datasus_sim/sim_cancer.db`), not from
the DATASUS download. The original data are large (2.3 GB compressed; 1.5 million deaths of all causes
in 2024 alone) and split into one file per year, so downloading and converting them was done once, by
hand, on 2026-12-03, with two standalone Python scripts that are not Snakemake rules and are kept, as they were
run, in [`scripts/sim/`](scripts/sim): `sim_to_sqlite.py` (the database) and `sim_all_causes.py` (deaths of all
causes, below). They ran in the conda environment `datasus`
(`cancer/envs/datasus.yaml`, in the git history at 5b7073a: Python 3.12,
pandas 2.3, NumPy 2.3 and, from PyPI, `pyreaddbc` 1.2.0):

1. **Download.** The 29 national files `DOBR1996.dbc` … `DOBR2024.dbc` (consolidated years) were downloaded
   from `ftp://ftp.datasus.gov.br/dissemin/publicos/SIM/CID10/DORES/` into `$DATA/datasus_sim/DORES/`
   (2.3 GB). Each file size was checked against the FTP listing, saved as
   `$DATA/datasus_sim/docs/ftp_listing_DORES_2026-12-03.txt`. The documentation from
   `…/SIM/CID10/DOCS/` (variable dictionary `Estrutura_do_SIM_2025.pdf`, older layouts, ICD-10 and
   municipality tables in `Docs_Tabs_CID10.zip`) went into `$DATA/datasus_sim/docs/`. The preliminary
   2025–2026 data (`SIM/PRELIM/`) were not used.
2. **Decompression.** `.dbc` is the DATASUS compressed version of a dBase (`.dbf`) file. Each file was
   decompressed with the Python package [`pyreaddbc`](https://pypi.org/project/pyreaddbc/) (`dbc2dbf`)
   into a temporary `.dbf`, deleted after reading.
3. **Reading.** The fixed-width `.dbf` records were read with NumPy. All fields were kept as text, exactly
   as in the source files (no recoding). Records flagged as deleted were dropped. Field names were
   upper-cased, because older files mix upper and lower case.
4. **Cancer filter.** Only deaths whose **underlying cause** (`CAUSABAS`) starts with `C` were kept, that is
   ICD-10 **C00–C97** (malignant neoplasms, the INCA/WHO definition of cancer mortality). Not included:
   in situ, benign and uncertain-behaviour neoplasms (D00–D48), and deaths where cancer appears only as
   an associated cause on the certificate.
5. **Column selection.** 20 of the 87 columns (2024 layout) were kept:

   | Group | Columns |
   |---|---|
   | Time | `DTOBITO` (date of death, `DDMMYYYY`), `DTNASC` (date of birth) |
   | Cause | `CAUSABAS` (underlying cause, ICD-10); `LINHAA`–`LINHAD`, `LINHAII` (causes in parts I and II of the certificate) |
   | Person | `IDADE` (coded age: unit + value, e.g. `478` = 78 years), `SEXO`, `RACACOR`, `ESTCIV`, `ESC` (schooling), `OCUP` (occupation) |
   | Place | `CODMUNRES` (municipality of residence, IBGE code), `CODMUNOCOR` (municipality of death), `LOCOCOR` (place of death) |
   | Care | `ASSISTMED` (medical assistance), `NECROPSIA` (autopsy), `ATESTANTE` (certifier) |

   The time of death (`HORAOBITO`) was also extracted at first and then removed from the database
   (`ALTER TABLE … DROP COLUMN`, then `VACUUM`).
6. **Database.** All years were appended to one table, `obitos`, with an extra column `ANO` (year of the
   source file). The layout of the files changed over time (40 columns in 1996, 87 in 2024): a column
   missing from a year's file is `NULL` in that year, while a field present but blank is an empty string
   `''`. Indexes on `ANO`, `CAUSABAS`, `DTOBITO` and `CODMUNRES`.

Result: **5,094,979 cancer deaths** (101,907 in 1996 to 259,084 in 2024), 21 columns, 781 MB
(SHA-256 starting with `aba0943c22cdf32a`). Caveats for the analysis: the fill rate of some columns grows
over time (e.g. race/colour 4% in 1996 vs 99% in 2024, the cause lines are empty in 1996), and 95 records
from 1996–2000 have an incomplete date of death.

### Deaths of all causes (done once, outside Snakemake)

The cancer share of all deaths needs the number of deaths of **all causes**, which the cancer database does
not hold. They were counted once from the same 29 raw files (`scripts/sim/sim_all_causes.py`, same decompression and
reading as above, `datasus` environment, 2026-12-03), keeping only three fields: `DTOBITO` (month of death), `CODMUNRES`
(state of residence = its first two digits) and `CAUSABAS` (to count cancer deaths with the same rule
as the database). The result is a small aggregated table,
`$DATA/datasus_sim/deaths_all_causes_by_month_uf.tsv` (year × month × state; columns `year`, `month`
(empty when the date is incomplete), `uf`, `deaths_all`, `deaths_cancer`; 9,496 rows).

Checks: **34,277,407 deaths** of all causes in 1996–2024 (908,883 in 1996, 1,832,649 at the COVID-19
peak in 2021, 1,532,015 in 2024); every death has a valid state of residence; the cancer counts of this
table equal those of the cancer database for every year and state (the `cancer_by_region` rule stops if
they ever differ).

Raw files, the database and the all-causes table are not in this repository: they live under
`$DATA/datasus_sim/`. The Snakefile stops with an error if the database or the all-causes table is missing.

### Population

Rates use the resident population from **DATASUS POPSVS** (Ministry of Health estimates based on IBGE,
methods note `NT-POPULACAO-RESIDENTE-2000-2024.pdf`): one file per year with the population by
municipality × sex × single year of age (0–79 and 80+). The 25 files `POPSBR00.zip` … `POPSBR24.zip`
were downloaded on 2026-12-03 from `ftp://ftp.datasus.gov.br/dissemin/publicos/IBGE/POPSVS/` into
`$DATA/datasus_pop/POPSVS/` (86 MB, sizes checked against the FTP listing in `$DATA/datasus_pop/docs/`).
Unlike the mortality database, these files are read directly by the `population` rule, which writes
`data/population_uf_sex_age.tsv` (year × state × sex × age) and `results/population_by_year.tsv`.

POPSVS starts in 2000, so **rates cover 2000–2024 only**; 1996–1999 deaths are shown as counts. The older
DATASUS/IBGE estimates for the 1990s use a different method and are not joined to this series, to avoid
an artificial break in 2000.

### SUS cancer cases: Painel-Oncologia

The DATASUS **Painel-Oncologia** (monitoring of Law 12.732/2012, start of treatment within 60 days) has one
record per case (national health card + ICD-10 code) diagnosed by pathology and/or treated in the SUS, with
the dates of diagnosis and first treatment, first treatment type, stage (at chemotherapy or radiotherapy),
age, sex and municipality of residence. The files `POBR2013.dbc` … `POBR2026.dbc` (~250 MB), the data
dictionary, the technical note and the TabWin support files were downloaded on 2026-12-03 from
`ftp://ftp.datasus.gov.br/dissemin/publicos/PAINEL_ONCOLOGIA/` into `$DATA/datasus_painel_oncologia/`
(`Dados/` and `docs/`; sizes checked against the FTP listing saved in `docs/`). The files are revised
monthly. The public files have the health-card field empty; they still hold birth dates, so only aggregated
counts (region × sex × age group × site) leave `$DATA`.

These are **SUS cases, not population incidence**: private care is missing, pathology of every site is
recorded only from May 2018, and treatment is linked months after diagnosis. The analysis uses the complete
years 2019–2023 (`painel` in `config.yaml`).

### Municipal income

Mean monthly household income per capita by municipality, downloaded by the rule `download_income` into
`cache/` (not versioned; the parsed table `data/income_municipality.tsv` is versioned):

| Year | Source | Unit |
|---|---|---|
| 2000 | Atlas do Desenvolvimento Humano (PNUD/IPEA/FJP, census 2000 microdata), Ipeadata API series `ADH_RDPC` | R$ at 2010 prices |
| 2022 | Census 2022, IBGE SIDRA table 10295 (variables 13431 mean, 13534 median), preliminary sample results (October 2025) | nominal R$ |

The IBGE SIDRA has no municipal mean income per capita for the 2000 census, hence the Atlas. The levels of
the two sources are not compared; the analysis ranks municipalities within each year.

### Air pollution and land use (exposome)

- **PM2.5.** Satellite-derived annual mean surface PM2.5 of the Atmospheric Composition Analysis Group,
  Washington University in St. Louis ([SatPM V6.GL.03](https://satpm.org/), CC BY 4.0), 0.01° grid, South
  America tile, years 1998–2002 (the first available, around the 2000 census), downloaded by `download_pm25`
  from the public S3 bucket `satpmdata` into `$DATA/acag_pm25/` (5 × ~46 MB). Municipal value = mean of the grid
  cells whose centre falls inside the municipality (nearest cell for 2 small island municipalities).
- **Land use.** [MapBiomas](https://brasil.mapbiomas.org/estatisticas/) Collection 11 (30 m Landsat, CC BY 4.0),
  area per land cover class × biome × municipality, downloaded by `download_mapbiomas` into `$DATA/mapbiomas/`
  (78 MB zip). Shares of the municipality's mapped area in 2000 and 2010: agriculture, soybean, sugar cane,
  pasture, natural forest and savanna, urban area, mining (class groups in `config.yaml`).
- The Brazilian Deprivation Index (IBP, CIDACS) was considered but is distributed only after a registration
  form; it is not used.

## Proof of concept: cancer mortality

The cancer analyses below develop the atlas methods on one outcome: descriptive epidemiology (trends, seasonality,
age, place) and then the exposome toolkit (SMR maps, ExWAS, spatial models, mixtures, non-linearity, replication,
variance explained, shared exposures between sites). **Archived 2026-12-05:** the outputs listed below are in
the git history (commit 5b7073a); only the tables listed under Layout (`data/cancer/`) remain in the working tree.

| Rule | Output | Content |
|---|---|---|
| `deaths_by_year`, `plot_deaths_by_year` | `results/deaths_by_year*.tsv`, `plots/deaths_by_year.png`, `plots/deaths_by_year_site.png` | Cancer deaths per year (with the population on a right axis); age-standardised death rate per year (2000–2024, both sexes) of the 8 sites with most deaths (3-character ICD-10 code) |
| `population` | `data/population_uf_sex_age.tsv`, `results/population_by_year.tsv` | Resident population per year × state × sex × age |
| `deaths_by_month` | `results/deaths_by_month.tsv` | Cancer deaths per month (348 months) |
| `cancer_by_region` | `results/cancer_by_region_year.tsv` | For Brazil and its five regions: share of all deaths caused by cancer (1996–2024), as a table (rates per 100,000 are in `results/asr_by_year.tsv`) |
| `age_standardised_rates`, `plot_asr` | `results/asr_by_year.tsv`, `results/asr_excluded.tsv`, `plots/asr_vs_crude.png`, `plots/asr_by_region.png` | Direct age-standardised death rates (Segi–Doll world standard, 5-year groups to 80+, Poisson 95% CI), 2000–2024, per year × area (Brazil, regions) × sex × site (all cancers and 10 sites set in `config.yaml`) |
| `joinpoint`, `plot_joinpoint` | `results/joinpoint_*.tsv`, `plots/joinpoint_trends.png`, `plots/joinpoint_aapc.png`, `plots/joinpoint_sensitivity.png` | Joinpoint regression of the yearly age-standardised rates (Brazil, 20 site × sex series): annual percent change per segment and average annual percent change; refitted before COVID-19 only, without 2020–2021 and with at most 2 joinpoints to check robustness |
| `download_municipality_mesh`, `municipality_asr`, `plot_asr_map` | `cache/ibge_*.geojson` (not versioned), `results/asr_municipality*.tsv`, `plots/asr_municipality_map.png` | Age-standardised rate (both sexes) of each of the 5,570 municipalities in 2000 and 2024, raw and empirical Bayes smoothed towards the state rate (table); side-by-side choropleth maps of the raw rates on the current IBGE municipal boundaries |
| `download_income`, `income_municipality`, `asr_by_income`, `plot_asr_income` | `data/income_municipality.tsv`, `data/municipality_deaths_pop_age.tsv`, `results/asr_by_income_group.tsv`, `results/asr_income_{summary,municipality}.tsv`, `plots/income_municipality_map.png`, `plots/asr_by_income.png` | Municipal income per capita (2000 Atlas DH, 2022 Census); age-standardised rate of each population-weighted income fifth of municipalities, rate ratio richest / poorest, Brazil and within regions |
| `download_life_expectancy`, `life_expectancy_municipality`, `plot_life_expectancy_map` | `data/life_expectancy_municipality.tsv`, `results/life_expectancy_summary.tsv`, `plots/life_expectancy_municipality_map.png` | Life expectancy at birth per municipality, 2000 vs 2010 (Atlas do Desenvolvimento Humano via Ipeadata `ADH_ESPVIDA`; no municipal Census 2022 update yet), fixed classes |
| `municipality_centroids` | `data/municipality_coordinates.tsv` | Mean latitude/longitude of each municipality (area-weighted centroid of the IBGE boundary polygon; 6-digit code as in `CODMUNRES`) |
| `stl_decomposition`, `plot_stl` | `results/stl_*.tsv`, `plots/stl_decomposition.png`, `plots/stl_seasonal_by_month.png` | STL decomposition (multiplicative, robust) of cancer deaths per day (monthly count ÷ days in the month, calendar removed) and deaths of all causes per day (reference); Ljung–Box tests of the remainder |
| `deaths_by_age` | `data/deaths_year_sex_age_site.tsv`, `results/age_at_death.tsv`, `results/deaths_by_age_excluded.tsv` | Cancer deaths per year × sex × 5-year age group × site; mean, median and quartiles of the age at death per site, sex and year (1996–2024) |
| `age_specific_rates` | `results/age_specific_rates.tsv`, `results/age_specific_trends.tsv` | Age-specific death rates (7 age groups set in `config.yaml`) per site and sex (both sexes, men, women; sex-specific sites for one sex), 2000–2024, and their annual percent change (quasi-Poisson regression on year) |
| `apc_model` | `results/apc_*.tsv` | Age-period-cohort models (ages 30–79, five 5-year periods 2000–2024) for every site of the age heatmaps, men and women (19 series): net and local drifts, cohort and period rate ratios, tests of cohort and period effects |
| `plot_age` | `plots/age_at_death.png`, `plots/death_pyramid.png`, `plots/age_specific_rates.png`, `plots/age_specific_trends_{both_sexes,men,women}.png`, `plots/apc_cohort_rr.png`, `plots/apc_local_drifts.png` | Figures of the age analyses |
| `stl_by_region`, `download_climate_normals`, `climate_by_region`, `plot_season_climate` | `results/stl_seasonal_by_region.tsv`, `results/stl_region_summary.tsv`, `results/climate_normals_*.tsv`, `cache/inmet_normals_*.xlsx` (not versioned), `plots/season_climate_by_region.png` | Seasonal effect (STL) of cancer deaths per day for Brazil and each region, next to the mean temperature, relative humidity, sunshine hours per day and rainfall per day per month (INMET climatological normals 1991–2020, station means per state, states weighted by population); deaths in a large left panel, climate in a 2 × 2 grid on the right |
| `download_inmet_stations`, `climate_stations_recent`, `climate_by_municipality`, `plot_climate_map` | `results/climate_stations_recent.tsv`, `results/climate_stations_qc.tsv`, `results/climate_municipality*.tsv`, `plots/climate_map_by_municipality.png` | Recent climate (mean 2023–2025) per INMET automatic station, spatial quality control, inverse-distance interpolation to the municipality centroids; 2 × 2 municipal maps (temperature, humidity, solar radiation, rainfall) with a diverging scale centred on Brazil's population-weighted mean |
| `immediate_cause`, `plot_immediate_cause` | `results/immediate_cause_*.tsv`, `plots/immediate_cause_seasonal.png` | Cancer deaths per month by immediate cause of death (first code of line A of the certificate, 2006–2024, grouped in `config.yaml`) and the STL seasonal effect of each group (small multiples) |
| `sex_site_immediate_cause`, `plot_sankey` | `results/sex_site_immediate_cause*.tsv`, `plots/sankey_sex_site_cause.png` | Sankey diagram of cancer deaths 2006–2024: sex → cancer site (top 8 + other) → immediate cause group (line A); drawn with matplotlib |
| `download_pm25`, `pm25_by_municipality`, `download_mapbiomas`, `land_cover_by_municipality`, `plot_air_land_map` | `data/municipality_pm25.tsv`, `data/municipality_land_cover.tsv`, `plots/air_land_cover_map.png` | PM2.5 per municipality (mean 1998–2002, env `spatial` with h5py) and land cover shares (2000, 2010); 2 × 3 maps |
| `download_atlas_series`, `certificate_indicators`, `exposome_matrix`, `exposome_correlation`, `plot_exposome` | `results/exposome_{matrix,variables}.tsv`, `results/exposome_correlation*.tsv`, `data/exposome_long.tsv`, `plots/exposome_correlation{,_within_state}.png` | Municipal exposome matrix (census year 2000): 29 variables in 8 domains (Atlas DH: income, inequality, education, urbanisation, housing, occupation; population density; PM2.5; MapBiomas land use; recent INMET climate; % cancer deaths in hospital and with unspecified site); Spearman correlation national and within states, Dutilleul's test (effective sample size for spatial autocorrelation) |
| `smr_municipality`, `plot_smr_map` | `results/smr_{municipality,summary}.tsv`, `plots/smr_municipality_map{,_eb}.png` | Standardised mortality ratio per municipality and cancer site, 2015–2024 (exact Poisson CI), raw and empirical Bayes smoothed towards the national level; 11-panel maps |
| `municipality_site_expected`, `exwas`, `plot_exwas` | `data/municipality_site_observed_expected.tsv`, `results/exwas*.tsv`, `plots/exwas_heatmap.png` | Exposome-wide association study: per cancer site and exposure, negative binomial model of municipal deaths 2015–2024 with expected deaths (indirect age-sex standardisation) as offset, adjusted for state fixed effects + certificate indicators, state-clustered SEs, BH FDR, Moran's I of residuals |
| `neighbour_graph`, `exwas_bym2_site`, `exwas_bym2_collect`, `plot_exwas_bym2` | `data/municipality_neighbours.tsv`, `data/bym2/*.tsv`, `results/exwas_bym2.tsv`, `plots/exwas_bym2_{heatmap,vs_nb}.png` | Spatial ExWAS: the same site × exposure models as Poisson GLMMs with a BYM2 random effect on the municipality neighbour graph (R-INLA, env `inla`), instead of state fixed effects; comparison with the non-spatial ExWAS |
| `mixture_qgcomp`, `plot_mixture` | `results/mixture_{qgcomp,weights}.tsv`, `plots/mixture_qgcomp.png` | Mixture model: quantile g-computation (non-bootstrap qgcomp, own Python implementation) of 15 deprivation-oriented exposures in quartiles, per cancer site, same NB model/offset/adjustment as the ExWAS plus climate covariates; joint RR per quartile, Q1→Q4, weights |
| `bkmr_site`, `bkmr_collect`, `plot_bkmr` | `data/bkmr/*.tsv`, `results/bkmr_*.tsv`, `plots/bkmr_{overall_pip,single_variable,univariate}.png` | Bayesian kernel machine regression (R package bkmr, env `bkmr`) of the log SMR of 5 sites on the same 15 deprivation exposures: overall mixture effect by quantile, posterior inclusion probabilities, single-exposure effects and exposure–response curves |
| `exwas_bym2_region`, `exwas_replication`, `plot_exwas_replication` | `data/bym2_region/*.tsv`, `results/exwas_{region,replication}.tsv`, `plots/exwas_replication_{heatmap,forest}.png` | Replication: the BYM2 ExWAS refitted within each of the 5 regions (independent sets of municipalities); number of regions with a significant effect in the national direction, DerSimonian–Laird pooled RR, I² |
| `variance_explained`, `plot_variance_explained` | `results/variance_explained.tsv`, `plots/variance_explained{,_single}.png` | Share of the between-municipality variation of the relative risk (negative binomial over-dispersion) explained by state, certificate indicators, each exposure, each domain and the whole exposome, in-sample, 10-fold and leave-one-state-out cross-validation |
| `exwas_site_similarity`, `plot_exwas_site_similarity` | `results/exwas_site_{similarity,clusters}.tsv`, `results/exwas_shared_exposures.tsv`, `plots/exwas_site_similarity.png` | Shared exposome architecture: correlation of the 27-exposure ExWAS profiles between cancer sites (bootstrap intervals), clustering, exposures shared by several sites |
| `exwas_nonlinear`, `plot_exwas_nonlinear` | `results/exwas_nonlinear{,_curves}.tsv`, `plots/exwas_nonlinear_{heatmap,curves}.png` | Non-linear exposure–response: natural cubic spline vs linear term in the adjusted negative binomial ExWAS (ΔAIC, likelihood-ratio test), curves of the RR against the median municipality |
| `database_schema` | `plots/database_schema.png` | Diagram of the data model (`docs/database.dbml`); fails if the documented columns differ from the files |
| `painel_aggregate` | `data/painel_cases*.tsv`, `results/painel_{qc,first_treatment,time_to_treatment}.tsv` | Painel-Oncologia `.dbc` files (env `dbc`) → SUS cancer cases per year, region, sex, age group and site; per month and category; first treatment, stage and time to treatment |
| `painel_analysis`, `plot_painel` | `results/painel_{asr,time_to_treatment_summary,stage}.tsv`, `plots/painel_*.png` | Age-standardised SUS case rates vs death rates (mortality-to-case ratio) by site and region, 2019–2023; share treated within 60 days by year, region and site; stage at first chemotherapy/radiotherapy |
| `painel_stl` | `results/painel_stl_{monthly,summary}.tsv`, `plots/painel_stl_decomposition_*.png` | STL decomposition of SUS malignant cases per day (monthly cases ÷ days in the month), 2019–2023 and 2013–2017 (before the May 2018 recording change), seasonal pattern held constant across years; working days per month (weekends, national holidays, Carnival) to measure the calendar part of the seasonality |
| `report` | `reports/report.html` | Report that explains every step, with the figures and numbers computed from the tables (not built by default while the results are being explored: `snakemake --use-conda reports/report.html`) |

Small reference tables written by hand: `data/icd10_cancer_sites.tsv` (short English names of ICD-10
C00–C97), `data/uf_regions.tsv` (IBGE state codes, names and regions) and
`data/standard_population_segi.tsv` (Segi–Doll world standard population, 85+ merged into 80+ because
POPSVS stops at 80+).

### Climate

Monthly **climatological normals 1991–2020** of INMET (Instituto Nacional de Meteorologia,
[Normais Climatológicas do Brasil](https://portal.inmet.gov.br/normais)): mean compensated temperature
(`TMEDSECA`), relative humidity (`UR`) and total sunshine hours (`INSO`) and accumulated rainfall (`PREC`), both shown per
day (total ÷ days in the month), per station and month, downloaded by the rule
`download_climate_normals` into `cache/` (not versioned) and read without an Excel package. Stations are
averaged per state and states per region, weighted by population. Rondônia has no station in any of the files,
Mato Grosso do Sul none for temperature and Roraima none for sunshine (Rondônia has no rainfall station either); they are left out of their region's mean.

For the **municipal maps**, the hourly records of INMET's **automatic stations** ([dados
históricos](https://portal.inmet.gov.br/dadoshistoricos), one zip per year, station coordinates in each file) for
2023–2025 are downloaded by `download_inmet_stations` into `$DATA/inmet_automatic/` (~300 MB). Per station:
daily values (mean temperature and humidity, total rainfall and global solar radiation, which replaces sunshine
hours because automatic stations do not record them), months with ≥ 15 valid days, years with 12 valid months,
stations with ≥ 2 valid years. Radiation stations that disagree with their neighbours (leave-one-out
inverse-distance value, |robust z| > 4) are excluded as faulty sensors. Station values are interpolated to the
municipality centroids (`data/municipality_coordinates.tsv`) by inverse-distance weighting of the 6 nearest
stations; no altitude correction, and Amazon municipalities can be several hundred km from a station.

### Methods

- **Age standardisation.** Direct method: the age-specific rates of each year are averaged with the weights
  of the Segi–Doll world standard population (used by INCA and GLOBOCAN). Deaths with unknown age are left
  out; deaths with unknown sex count only for both sexes.
- **Joinpoint regression.** Implemented in Python (`scripts/mortality/joinpoint.py`), following the NCI
  Joinpoint method: ln(rate) fitted by weighted least squares as a continuous piecewise-linear function of
  year, joinpoints on observed years found by grid search (0–3 joinpoints, at least 2 years from either end
  and between joinpoints), number of joinpoints chosen by BIC. This is not the NCI program, whose default
  selection is a permutation test, so results can differ slightly. The joinpoint years are sensitive to
  the model choice; the AAPC is not.
- **Municipal rates.** Municipality of residence, codes matched on their first 6 digits (deaths use 7 digits
  until 2005 and 6 after). Most municipalities have few deaths in one year (54% had fewer than 5 in 2000),
  so the raw rates are noisy; the maps show them unsmoothed (grey = no cancer death). An empirical Bayes rate
  (Marshall's method of moments, applied to the age-standardised rate; each rate shrunk towards its state's
  rate with a weight that grows with the municipality's population) is also computed and kept in the table.
- **Rates by municipal income.** Municipalities ranked by mean household income per capita (2000 for the 2000
  deaths, Census 2022 for the 2024 deaths) and cut into five population-weighted groups (national cut
  points for Brazil, within-region cut points for each region). The rate of a group is directly
  standardised from its deaths and population pooled by age group; rate ratio richest / poorest fifth with
  a log-normal 95% CI. Ecological comparison of places, strongly affected by death registration in 2000.
- **STL decomposition.** statsmodels STL on the log of deaths per day (monthly count ÷ days in the month,
  so the calendar, 28–31 days and leap years, does not look like seasonality; multiplicative), robust fit,
  seasonal window 13 years, trend window 25 months.
- **Age-specific trends.** Poisson regression of the yearly deaths of each site × sex × age group on calendar
  year, log population as offset, over-dispersion estimated (quasi-Poisson); APC = 100 (e^slope − 1). Cells
  with fewer than 100 deaths over the period get no estimate.
- **Age-period-cohort model.** Lexis table of 5-year age groups × 5-year periods, Poisson model with
  over-dispersion, log rate = age + period + cohort effects. The linear trends are not identifiable
  (cohort = period − age), so only estimable functions are reported, as in the NCI APC Web Tool (Rosenberg
  et al. 2014): net drift, local drifts, and cohort and period rate ratios (curvature plus net drift,
  relative to the middle cohort or period); F tests of the cohort and period curvatures against the
  age-period and age-cohort models. Own Python implementation (`scripts/mortality/apc_model.py`).
- **Exposome: observed and expected deaths.** Cancer deaths per municipality and site over 2015–2024; expected
  deaths from the national sex × 5-year-age rates of the same period applied to the municipal population
  (indirect standardisation), so SMR = 1 is the national level. Exposures are z-scores (log(1 + x) first for
  those with |skewness| > 2) and, for the mixture models, oriented so that higher = more deprived.
- **SMR smoothing.** Poisson–gamma empirical Bayes (Clayton & Kaldor; Marshall's method of moments) with one
  national prior per site, so municipalities with few expected deaths are pulled towards the national level.
- **ExWAS.** One model per site × exposure, offset log(expected deaths), adjusted for the certificate indicators:
  (1) negative binomial with state fixed effects and state-clustered SEs, Benjamini–Hochberg FDR; (2) Poisson with
  a BYM2 random effect (scaled ICAR + unstructured; PC priors P(σ > 1) = 0.01, P(φ < 0.5) = 0.5; Riebler et al.
  2016) on the queen-contiguity graph of the IBGE mesh, islands linked to the nearest municipality, fitted with
  INLA. Effects are reported per SD and marked only when RR ≥ 1.2 or ≤ 0.83 (weak effect or larger). Exposures
  that vary smoothly in space (climate) are confounded with the spatial effect, so the two models can disagree
  for them.
- **Quantile g-computation.** Non-bootstrap form (Keil et al. 2020): all exposures in quartiles in one negative
  binomial model; ψ = sum of their coefficients = log RR when every exposure rises one quartile; weights =
  share of the positive or negative part of ψ.
- **BKMR.** Bobb et al. 2015, R package `bkmr` 0.2.2: log SMR (municipalities with ≥ 5 expected deaths) =
  h(exposures) + linear covariates (state, climate, certificate indicators) + error, Gaussian kernel,
  hierarchical variable selection with the domains as groups, Gaussian predictive process with 100 knots,
  10,000 MCMC iterations (first half burn-in). Captures non-linear and interacting effects that the linear
  g-computation misses.

Environments, each with a `*.linux-64.pin.txt` lock file: `envs/report.yaml` (aggregation, figures, report),
`envs/timeseries.yaml` (SciPy and statsmodels), `envs/dbc.yaml` (Painel-Oncologia `.dbc` files),
`envs/spatial.yaml` (h5py, NetCDF4 grids), `envs/bkmr.yaml` and `envs/inla.yaml` (R). Two R packages are not on
conda-forge and are installed at a fixed version by a post-deploy script next to the env file: `bkmr` 0.2.2 from
CRAN and `INLA` 26.08.07 from the INLA repository.

## Reports

Not published for now: the results are being explored and `reports/report.html` will be rebuilt once its content
is chosen.

## Layout

Renamed from `time-series` on 2026-12-05 and refocused the same day as a municipal exposome atlas.

- `Snakefile`, `config.yaml`, `envs/` (pinned conda environments), `reports/`, `scripts/` (all scripts, grouped by
  role; `scripts/html_report.py` builds the reports).
- `data/`, `results/`, `plots/`: the **exposome** at the folder roots (layers, long table, dictionary, maps, MFA,
  correlations) plus shared inputs (municipal mesh tables, population and SIM deaths by municipality × sex × age ×
  cause, `standard_population_segi.tsv`, `life_expectancy_municipality.tsv` from the Atlas DH 2000/2010).
- `<folder>/neurodegenerative_diseases/`: the neurodegenerative outcomes (observed / expected deaths, SMR maps,
  change and trend ExWAS); one sub-folder per future outcome group as well. Logs follow the same layout.
- `data/cancer/`: ready-to-use tables of the archived cancer proof of concept: `municipality_certificate_indicators.tsv`
  (% of cancer deaths in hospital and with unspecified site, 2015–2024), `painel_cases.tsv` and `painel_cases_month.tsv`
  (Painel-Oncologia SUS cases by year, region, sex, age and site; monthly by category), `icd10_cancer_sites.tsv`
  (ICD-10 C00–C97 names), `municipality_site_observed_expected.tsv` (observed / expected deaths per site and
  municipality, 2015–2024), `change_observed_expected.tsv` (same for 2005–2014 and 2015–2024),
  `deaths_year_sex_age_site.tsv` (cancer deaths by year × sex × 5-year age × site, 1996–2024). Everything else of the
  cancer project is in the git history (commit 5b7073a).
- Raw sources stay in `$DATA` (a mechanical HD here) and are read only by the build rules; analyses read the tables in
  `data/` and `results/` (repository disk). Large analysis copies (`data/**/*.tsv.gz`) are git-ignored and rebuilt by
  `snakemake` from `$DATA`.

## Running

```bash
conda activate genomic-variants      # Snakemake 9
snakemake -n --use-conda             # dry-run of the exposome workflow (root)
snakemake --use-conda --cores 2
```

The cancer project is archived; to rerun it, restore the `cancer/` folder from commit 5b7073a and `cancer/Snakefile`
from commit 1b7d09e, and run Snakemake from `cancer/`.

`$DATA` must point to the folder that holds `datasus_sim/` (with `sim_cancer.db` and
`deaths_all_causes_by_month_uf.tsv`), `datasus_pop/POPSVS/`, `datasus_painel_oncologia/Dados/` and the
folders created by the download rules (`inmet_automatic/`, `acag_pm25/`, `mapbiomas/`).

The BKMR models take several hours (about 6 h for all cancers, 5,564 municipalities); the BYM2 ExWAS about 50
minutes on 8 cores.

## License

MIT (code). DATASUS data are public and subject to the Brazilian Ministry of Health terms of use. SatPM PM2.5
and MapBiomas data are CC BY 4.0.
