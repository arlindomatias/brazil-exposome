# Time series: disease trends from public health data

Reproducible Snakemake workflows for time-series analysis of real, public health data. The focus is on how
outcomes change over time (trends, seasonality, structural breaks, forecasting, multivariate dynamics),
not on differential omics.

| Folder | Dataset | Input | What it does |
|---|---|---|---|
| [`datasus_cancer_mortality/`](datasus_cancer_mortality) | [DATASUS SIM](https://datasus.saude.gov.br/) (Brazilian Mortality Information System), 1996–2024 | SQLite database of cancer deaths (ICD-10 C00–C97 as underlying cause), one record per death | Aggregates the deaths into time series and analyses them over time. Done: yearly counts (total and by cancer site, with population); cancer share of all deaths by region (table); age-standardised rates (Brazil, regions, sex, site); joinpoint trend regression (APC/AAPC) with a sensitivity analysis; STL decomposition of the monthly series with residual diagnostics; municipal maps of the age-standardised rate (2000 vs 2024, empirical Bayes smoothed); age at death, age–sex pyramid, age-specific rate trends and age-period-cohort models. Planned: COVID-19 counterfactual (SARIMA), seasonality by region |

## Data

**DATASUS SIM.** Death certificate microdata for all of Brazil from the Mortality Information System (SIM)
of the Brazilian Ministry of Health: one record per death, with date, underlying cause (ICD-10), the
causes written on the certificate, demographics and place of residence and death.

### How the input database was obtained (done once, outside Snakemake)

The Snakemake workflow **starts from a local SQLite database** (`$DATA/datasus_sim/sim_cancer.db`), not from
the DATASUS download. The original data are large (2.3 GB compressed; 1.5 million deaths of all causes
in 2024 alone) and split into one file per year, so downloading and converting them was done once, by
hand, on 2026-12-03, with standalone Python scripts that are not part of this repository. They ran in a
conda environment named `datasus` (Python 3.12, pandas 2.3, NumPy 2.3 and, from PyPI,
`pyreaddbc` 1.2.0):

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
not hold. They were counted once from the same 29 raw files (same decompression and reading as above,
`datasus` environment, 2026-12-03), keeping only three fields: `DTOBITO` (month of death), `CODMUNRES`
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

## Analyses (`datasus_cancer_mortality`)

| Rule | Output | Content |
|---|---|---|
| `deaths_by_year`, `plot_deaths_by_year` | `results/deaths_by_year*.tsv`, `plots/deaths_by_year.png`, `plots/deaths_by_year_site.png` | Cancer deaths per year (with the population on a right axis); age-standardised death rate per year (2000–2024, both sexes) of the 8 sites with most deaths (3-character ICD-10 code) |
| `population` | `data/population_uf_sex_age.tsv`, `results/population_by_year.tsv` | Resident population per year × state × sex × age |
| `deaths_by_month` | `results/deaths_by_month.tsv`, `results/monthly_share.tsv` | Cancer deaths per month (348 months), and each month's share of its year's deaths |
| `cancer_by_region` | `results/cancer_by_region_year.tsv` | For Brazil and its five regions: share of all deaths caused by cancer (1996–2024) and crude cancer deaths per 100,000 inhabitants (2000–2024), as a table |
| `age_standardised_rates`, `plot_asr` | `results/asr_by_year.tsv`, `results/asr_excluded.tsv`, `plots/asr_vs_crude.png`, `plots/asr_by_region.png` | Direct age-standardised death rates (Segi–Doll world standard, 5-year groups to 80+, Poisson 95% CI), 2000–2024, per year × area (Brazil, regions) × sex × site (all cancers and 10 sites set in `config.yaml`) |
| `joinpoint`, `plot_joinpoint` | `results/joinpoint_*.tsv`, `plots/joinpoint_trends.png`, `plots/joinpoint_aapc.png`, `plots/joinpoint_sensitivity.png` | Joinpoint regression of the yearly age-standardised rates (Brazil, 20 site × sex series): annual percent change per segment and average annual percent change; refitted before COVID-19 only, without 2020–2021 and with at most 2 joinpoints to check robustness |
| `download_municipality_mesh`, `municipality_asr`, `plot_asr_map` | `cache/ibge_*.geojson` (not versioned), `results/asr_municipality*.tsv`, `plots/asr_municipality_map.png` | Age-standardised rate (both sexes) of each of the 5,570 municipalities in 2000 and 2024, raw and empirical Bayes smoothed towards the state rate; side-by-side choropleth maps on the current IBGE municipal boundaries |
| `stl_decomposition`, `plot_stl` | `results/stl_*.tsv`, `plots/stl_decomposition.png`, `plots/stl_seasonal_by_month.png`, `plots/stl_residual_acf.png` | STL decomposition (multiplicative, robust) of monthly cancer deaths, cancer deaths per day (calendar removed) and deaths of all causes per day (reference); autocorrelation, partial autocorrelation and Ljung–Box tests of the remainder |
| `deaths_by_age` | `data/deaths_year_sex_age_site.tsv`, `results/age_at_death.tsv`, `results/deaths_by_age_excluded.tsv` | Cancer deaths per year × sex × 5-year age group × site; mean, median and quartiles of the age at death per site, sex and year (1996–2024) |
| `age_specific_rates` | `results/age_specific_rates.tsv`, `results/age_specific_trends.tsv` | Age-specific death rates (7 age groups set in `config.yaml`) per site and sex, 2000–2024, and their annual percent change (quasi-Poisson regression on year) |
| `apc_model` | `results/apc_*.tsv` | Age-period-cohort models (ages 30–79, five 5-year periods 2000–2024) for 6 series: net and local drifts, cohort and period rate ratios, tests of cohort and period effects |
| `plot_age` | `plots/age_at_death.png`, `plots/death_pyramid.png`, `plots/age_specific_rates.png`, `plots/age_specific_trends.png`, `plots/apc_cohort_rr.png`, `plots/apc_local_drifts.png` | Figures of the age analyses |
| `report` | `reports/report.html` | Report that explains every step, with the figures and numbers computed from the tables |

Small reference tables written by hand: `data/icd10_cancer_sites.tsv` (short English names of ICD-10
C00–C97), `data/uf_regions.tsv` (IBGE state codes, names and regions) and
`data/standard_population_segi.tsv` (Segi–Doll world standard population, 85+ merged into 80+ because
POPSVS stops at 80+).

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
  so the maps show rates smoothed by empirical Bayes (Marshall's method of moments, applied to the
  age-standardised rate): each rate is shrunk towards its state's rate with a weight that grows with the
  municipality's population. The raw rates are kept in the table.
- **STL decomposition.** statsmodels STL on the log of the monthly counts (multiplicative), robust fit,
  seasonal window 13 years, trend window 25 months. Fitted to deaths per day as well, to separate the
  calendar (28–31 days, leap years) from seasonality.
- **Age-specific trends.** Poisson regression of the yearly deaths of each site × sex × age group on calendar
  year, log population as offset, over-dispersion estimated (quasi-Poisson); APC = 100 (e^slope − 1). Cells
  with fewer than 100 deaths over the period get no estimate.
- **Age-period-cohort model.** Lexis table of 5-year age groups × 5-year periods, Poisson model with
  over-dispersion, log rate = age + period + cohort effects. The linear trends are not identifiable
  (cohort = period − age), so only estimable functions are reported, as in the NCI APC Web Tool (Rosenberg
  et al. 2014): net drift, local drifts, and cohort and period rate ratios (curvature plus net drift,
  relative to the middle cohort or period); F tests of the cohort and period curvatures against the
  age-period and age-cohort models. Own Python implementation (`scripts/mortality/apc_model.py`).

Environments: `envs/report.yaml` (aggregation, figures, report) and `envs/timeseries.yaml` (SciPy and
statsmodels for the time-series analyses), each with a `*.linux-64.pin.txt` lock file.

## Reports

| Project | Report |
|---|---|
| `datasus_cancer_mortality` | [Cancer mortality in Brazil, 1996–2024](https://arlindomatias.github.io/time-series/datasus_cancer_mortality/reports/report.html) |

## Layout

Each project folder has `data/` (inputs and intermediate tables), `results/` (final tables only),
`plots/` (figures), `envs/` (pinned conda environments) and `reports/` (self-contained HTML report).
Scripts live in the repository-level `scripts/` folder, grouped by role; `scripts/html_report.py` builds
every report.

## Running

```bash
conda activate genomic-variants      # Snakemake 9
cd datasus_cancer_mortality
snakemake -n --use-conda             # dry-run
snakemake --use-conda --cores 2
```

`$DATA` must point to the folder that holds `datasus_sim/` (with `sim_cancer.db` and
`deaths_all_causes_by_month_uf.tsv`) and `datasus_pop/POPSVS/`.

## License

MIT (code). DATASUS data are public and subject to the Brazilian Ministry of Health terms of use.
