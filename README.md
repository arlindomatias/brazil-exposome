# Brazil exposome atlas

An open, reproducible **atlas of the exposome of Brazil's 5,570 municipalities**. It covers the census years 2000,
2010 and 2022 and uses only public data. Researchers can join it to any municipal health outcome.

**Report:** <https://arlindomatias.github.io/brazil-exposome/reports/report.html>. It has the figures, methods and
full results.

One Snakemake workflow builds two parts:

- **Exposome**: 84 variables in 8 layers, with maps, correlations and a multiple factor analysis. Files are at the
  root of `data/`, `results/` and `plots/`.
- **Outcomes**: one sub-folder per outcome group in the same three folders. The current group is
  `neurodegenerative_diseases/`, with deaths (SIM) and SUS hospital admissions (SIH).

## Exposome

### Key and years

Tables join on `mun`, the 6-digit IBGE municipality code. Geography tables in `data/`:

- `municipality_names.tsv`: names, states and regions;
- `municipality_coordinates.tsv`: centroids;
- `municipality_area.tsv`: official area, the denominator of every per-km² variable;
- `municipality_neighbours.tsv`: neighbour graph.

Sources without a census-year value use a window of ± 2 years or the nearest edition. Sources that start after 2000
leave 2000 empty.

### Layers

| Layer | Content | Years |
|---|---|---|
| `physical` | Coordinates, altitude, relief; temperature, humidity, radiation, rainfall, dry months, with 1991–2020 normals | 2000, 2010, 2022 |
| `socioeconomic` | Income, Gini, poverty, education, work, housing, sanitation, urbanisation, density, age and sex structure | 2000, 2010, 2022; Gini, urban population and joint water and sewage end in 2010 |
| `ethnicity` | Five IBGE colour or race shares | 2000, 2010, 2022 |
| `health_supply` | Beds, ICU, doctors, nurses, scanners, Family Health Strategy; distances to care; screening; infant vaccination | 2010, 2022; vaccination 2010 only |
| `nutrition` | Adult obesity and SISVAN coverage | 2010, 2022 |
| `environment` | PM2.5, NO2, fire hotspots, land use | 2000, 2010, 2022; fire from 2010 |
| `pesticides` | Farms using pesticides; confirmed poisonings | 2010, 2022 |
| `hazards` | Disaster records, displaced people, drought (SPEI-12), hot days | 2000, 2010, 2022 |

Start with these files:

- [`results/exposome_long.tsv`](results/exposome_long.tsv): every value as `mun`, `year`, `variable`, `value`;
- [`results/exposome_dictionary.tsv`](results/exposome_dictionary.tsv): unit, source, notes and coverage per variable;
- [`results/exposome_dictionary_years.tsv`](results/exposome_dictionary_years.tsv): statistics per variable and year;
- `results/layer_<layer>.tsv`: one wide table per layer, with its `_variables.tsv` dictionary.

### Maps and summaries

A subset of the variables is mapped: 28 in 2000, 39 in 2010 and 36 in 2022. The correlations, factor analysis and
outcome models use this same subset. It is set in `maps.grids` of `config.yaml`.

| Output | Files |
|---|---|
| Municipal maps | `plots/*_municipality_map.png` |
| Mapped values and classes | [`results/maps_data.xlsx`](results/maps_data.xlsx) |
| Spatially corrected Spearman correlations | `plots/maps_correlation_{2000-2010,2022}.png`, `results/maps_correlation*` |
| Multiple factor analysis, between and within states | `plots/maps_mfa_*.png`, `results/maps_mfa_*.tsv` |
| Population pyramids | `plots/population_pyramid_*.png`, `results/population_pyramids.tsv` |

### Methods

- **Grids.** Climate is an area-weighted mean over each municipality. PM2.5, NO2 and altitude average the cells whose
  centre is inside. Fire hotspots are placed by point-in-polygon.
- **Socioeconomic definitions.** 2000 and 2010 come from the Atlas of Human Development. 2022 comes from the closest
  Census 2022 table. Definitions differ for poverty, formal work, garbage collection and occupation. The dictionary
  records these differences; they are not harmonised.
- **Map classes.** Maps use quintiles pooled over the years. PM2.5 and climate use continuous scales.
- **Correlations.** Dutilleul's test corrects for spatial autocorrelation. Benjamini–Hochberg runs within each period.
- **Factor analysis.** Variables enter as weighted ranks. Municipalities are weighted by the square root of population.

## Neurodegenerative diseases

The question: is the exposome of earlier census years associated with mortality beyond age and sex?

| Category | Outcomes (ICD-10) |
|---|---|
| Neurodegenerative | Alzheimer (G30), Parkinson (G20), other degenerative (G31) |
| Mixed | All dementias (F00–F03, G30, G31), unspecified dementia (F03), non-Alzheimer dementia on any certificate line |
| Non-degenerative comparators | Vascular dementia (F01), multiple sclerosis (G35), epilepsy (G40–G41), stroke (I60–I64) |

### Analyses

Deaths and admissions run through the same scripts in `scripts/outcomes/`. Admission files start with `admissions_`.
Tables are in `results/neurodegenerative_diseases/` and figures in `plots/neurodegenerative_diseases/`.

| Analysis | Method | Files |
|---|---|---|
| Ratio maps | Observed / expected by age and sex, empirical Bayes; deaths 2000–2010 and 2015–2019, admissions 2008–2010 and 2015–2019 | `*smr_map*`, `*smr_quintiles*` |
| Trends | Segi age-standardised rates and joinpoint; deaths 2000–2024, admissions 2008–2024 | `*asr_*`, `*joinpoint_*` |
| Age–period–cohort | Poisson models, ages 60–89, by region and sex | `*apc_*` |
| Socioeconomic gradient | Ratio by fifth of income and illiteracy | `*smr_*fifth*` |
| Change ExWAS | Binomial model of the change between the two periods, per SD of the mean 2000 and 2010 exposome; adjusted for state and registration or SUS access | `*exwas_outcomes_change*` |
| Sex | Ratios and change ExWAS within men and women | `*sex*` |
| Robustness | Well-registered municipalities, death and admission concordance, control outcomes, splines, variance explained, mixtures | `*restricted*`, `exwas_source_concordance*`, `exwas_negative_controls*`, `*nonlinear*`, `*variance*`, `*mixture*` |
| Diagnosis | SUS drug dispensing (CEAF), death certificate fields, ExWAS adjusted for both | `ceaf_*`, `certificate_*`, `exwas_change_diagnosis*` |
| Person-level risk | Risk of certified death from age, sex and municipal exposome; cross-validated | `risk_model_*` |
| Hospital outcomes | In-hospital mortality, stay, ICU use and cost | `admissions_hospital_outcomes.tsv` |

### Main results

- **Rising rates.** Dementia mortality rose from 1.55 to 9.29 per 100,000 between 2000 and 2024. The rise was faster
  in the North and Northeast. Ill-defined causes fell over the same years.
- **Regional gap.** Dementia mortality is highest in the South and Southeast and lowest in the North. The richest
  income fifth had 11 times the ratio of the poorest in 2000–2010, and 3.7 times in 2015–2019.
- **Catching up.** Deaths rose faster in poorer municipalities. The poverty RR per SD is 1.38 for dementia and 1.51
  for Alzheimer. Admissions show the same pattern, with 2.5 and 2.6.
- **Robustness.** The pattern holds in municipalities with good registration. Control causes show it too, but more
  weakly: 1.10 for all causes. Parkinson deaths have no marked exposure.
- **Diagnosis.** Alzheimer drug dispensing follows the same income gradient as deaths. Adjusting for it shrinks the
  log RRs by about a quarter.
- **Prediction.** Age explains almost all individual risk. Among people of the same age and sex, the exposome AUC is
  about 0.60.

**How to read them.** These are ecological associations with *certified* disease. Much of the gradient reflects access
to diagnosis and certification. It does not show that poverty causes or prevents dementia.

## Data sources

The arrow separates the years available from the years used. Units, processing and notes per variable are in the
[dictionary](results/exposome_dictionary.tsv).

### Exposome sources

| Source | Used for | Period | Main caveat |
|---|---|---|---|
| **Atlas do Desenvolvimento Humano**, via Ipeadata | Socioeconomic variables | 1991–2010 → 2000, 2010 | No 2022 edition; 6 newer municipalities missing |
| **IBGE Census 2022** (SIDRA 10295, 10296, 10135, 10061, 10266, 9940, 9541, 6909, 7555, 10262) | Socioeconomic variables | 2022 | Some definitions differ from the Atlas |
| **IBGE IPCA** (SIDRA 1737) | Income deflator | 1979–present → Aug 2010, Jul 2022 | Income is in R$ of August 2010 |
| **IBGE censuses, colour or race** (SIDRA 136, 9605) | Ethnicity | 1991–2022 → 2000, 2010, 2022 | Asian-descendant share overcounted in 2010 |
| **DATASUS POPSVS** | Population, density, age and sex structure | 2000–2024 | Open age group at 80+ |
| **DATASUS CNES** | Health-care supply and distances | 2005 onwards → July 2010, July 2022 | Counts services where they are, not who uses them |
| **DATASUS SIA**, via TabNet | Mammograms and Pap smears | 2008 onwards → 2008–2012, 2020–2024 | SUS only; repeated exams count again |
| **DATASUS SI-PNI** | Infant vaccination | 1994–2019 → 2008–2012 | By place of vaccination; can exceed 100% |
| **SISVAN** (OpenDataSUS) | Adult obesity | 2008–2023 → 2010, 2022 | Covers primary-care users: 5.6% of adults in 2010, 17.1% in 2022 |
| **BR-DWGD** v3.2.4 | Climate, SPEI-12, hot days | 1961–2025 → census windows, 1991–2020 normal | TX90p is sensitive on the Northeast coast |
| **WorldClim 2.1** elevation | Altitude and relief | Static | About 1 km grid |
| **ACAG / WashU SatPM** V6.GL.03 | PM2.5 | 1998–2024 → census windows | Satellite-derived |
| **Anenberg et al. 2022** (figshare 12968114) | NO2 | 1990–2020 → 2000, 2008–2012, 2018–2020 | 2022 uses 2018–2020; area means dilute urban peaks |
| **INPE BDQueimadas** | Fire hotspots | 2003–2025 → 2008–2012, 2020–2024 | Counts detections, not burned area |
| **MapBiomas** Collection 11 | Land use | 1985–2025 → 2000, 2010, 2022 | No Fernando de Noronha |
| **IBGE Censo Agropecuário** (SIDRA 1459, 6851) | Farms using pesticides | 2006 → 2010; 2017 → 2022 | Use only, not quantity |
| **DATASUS SINAN** (IEXO) | Pesticide poisonings | 2007–2026 → 2008–2012, 2020–2024 | Notification grew over time; 2023–2024 are preliminary |
| **Atlas Digital de Desastres** (S2iD) | Disasters | 1991–2025 → census windows | Reporting improved; years are not comparable |
| **IBGE** mesh, area and localities APIs | Boundaries, area, names | Current division | The simplified mesh is not used for area |
| **SISAGUA** | Evaluated, not used | 2014–2025 → 2020–2024 | Most pesticide "detections" are [laboratory artefacts](results/pesticide_sources_comparison.tsv) |

### Outcome sources

| Source | Used for | Period | Main caveat |
|---|---|---|---|
| **DATASUS SIM** | Deaths by underlying cause, any mention and certificate fields | 1996–2024 → 2000–2024 | Registration quality varies by place and time |
| **DATASUS SIH/SUS** | Hospital admissions | 2008–2026 → 2008–2024 | SUS-financed only; long-stay continuations left out |
| **DATASUS SIA/SUS**, APAC-medication | CEAF drug dispensing | 2008–2024 | 2–6 state-months missing per year; a patient on two drugs counts twice |
| **DATASUS POPSVS** | Rate denominators | 2000–2024 | Open age group at 80+ |
| **IBGE population projections**, 2024 revision | Age–period–cohort denominators | 2000–2070 → 2000–2024 | By state, ages to 90+ |
| **Segi–Doll** world standard | Age standardisation | Fixed | 85+ merged into 80+ |

## Running

```bash
conda activate genomic-variants      # Snakemake 9
snakemake -n --use-conda             # dry-run
snakemake --use-conda --cores 2      # tables and figures
snakemake --use-conda reports/report.html   # report, not in the default target
```

- `$DATA` must point to the raw sources, with one sub-folder per `dataset` key of `config.yaml`. Only the build rules
  read it. Analyses read `data/` and `results/`.
- Download rules fill most sub-folders. Two need a manual download: `anenberg_no2/` and `datasus_pop/POPSVS/`.
- Large tables (`data/**/*.tsv.gz`) are not versioned. Snakemake rebuilds them from `$DATA`.
- Snakemake does not track edits to `config.yaml`. Rebuild with
  `snakemake --use-conda <targets> --forcerun <rules>`.

## License

MIT (code). DATASUS and IBGE data are public and subject to their terms of use. SatPM PM2.5 and MapBiomas
data are CC BY 4.0; each source keeps its own terms.
