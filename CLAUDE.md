# brazil-exposome repository

**A municipal exposome atlas of Brazil** (5,570 municipalities, census years 2000, 2010, 2022) linked to DATASUS
health outcomes; one Snakemake workflow at the root. Created 2026-12-03 as `time-series`, renamed
`arlindomatias/brazil-exposome` 2026-12-05 (the old name only redirects: never `gh repo delete` it). Outcome groups:
**neurodegenerative diseases** (SIM deaths + SIH admissions). Births (SINASC) were removed 2026-12-07. Cancer mortality was the proof of concept (archived 2026-12-05).

**This file holds only what is current.** The full dated log (every request, intermediate numbers, superseded
decisions, the whole cancer project) is in `CLAUDE.history.md` (local, git-ignored, condensed out of here on
2026-12-06): grep it when a detail is needed (e.g. why a choice was made, earlier results).

## Project goal and working mode
- Goal (user, 2026-12-05): an atlas other researchers can consult, linking the exposome to many DATASUS outcomes.
  Exposome layers stay outcome-agnostic (outcome-specific adjusters are not layers); outcome code is generic and
  config-driven (`scripts/outcomes/`).
- **Exploration mode** (user, 2026-12-04): record decisions and results here; do not rebuild `reports/report.html`
  or edit the README after each step, only when asked. Exception: the README "Sources at a glance" table is updated
  whenever a source is added. Last README update: 2026-12-06 (death ↔ admission parity, SIH section rewritten); last report
  build: 2026-12-07 (user: "atualize o report html"; adds the section "Diagnosis and certification": CEAF, certificates,
  diagnosis-adjusted ExWAS; 25 MB). Rebuilt again the same day after the IVS / IBP / births removal and the two-period
  correlation matrices (23 MB); README updated for those removals only. Rebuilt once more that day after removing motor neuron / Huntington (22.6 MB; README too). README completed 2026-12-07 (user request): CEAF, certificates, diagnosis-adjusted ExWAS, the SIA APAC and SIM certificate source rows, risk model.
- Commit and push each step (message ends with the Co-Authored-By line).
- When a choice is mine (not the user's), tell the user and record it as "my choice".

## Layout (user decisions 2026-12-05; exception to the global multi-project standard: ONE project at the root)
- Root: `Snakefile` (~90 rules), `config.yaml` (every dataset-specific setting), `envs/` (dbc, excel, inla +
  post-deploy, raster, report, spatial, timeseries; each with `*.linux-64.pin.txt`), `scripts/<role>/`, `reports/`,
  `cache/` (API downloads), `logs/`. New top-level folders are fine when justified.
- **Exposome at the roots of `data/`, `results/`, `plots/`; one sub-folder per outcome group**
  (`<folder>/neurodegenerative_diseases/` incl. SIH admissions; logs too).
- `data/cancer/`: ready-to-use tables of the archived cancer project; `data/standard_population_segi.tsv` and
  `data/life_expectancy_municipality.tsv` (Atlas DH 2000/2010) kept from it.
- **Analyses read the repository, never `$DATA`** (user, 2026-12-05: repo on NVMe, `$DATA=/path/to/datasets` on a
  mechanical HD). Only build/aggregation rules read `$DATA`. Shared analysis copies (git-ignored, rebuilt):
  `data/population_municipality_sex_age.tsv.gz` (POPSVS 2000–2024, 5-year groups, 80+ open) and
  `data/deaths_municipality_sex_age_cause.tsv.gz` (SIM 1996–2024, 3-character underlying cause; sex 0 = unknown,
  empty age = unknown). State-level, ages to 90+ (APC only): `data/population_uf_sex_age_projection.tsv`
  (IBGE projections, versioned) and `data/neurodegenerative_diseases/deaths_state_sex_age.tsv.gz` (git-ignored).
- Versioned: tables and plots (`plots/` versioned again since 2026-12-05) and the Excel workbooks
  (`results/maps_data.xlsx`, `results/maps_correlation.xlsx`: user-requested exceptions to "results = TSV only").
  Git-ignored: `CLAUDE*`, `logs/`, `/data/*.tsv.gz`, `/data/*/*.tsv.gz`, temp per-year folders.
- Manual downloads (no rule; the Snakefile only reads them): Anenberg NO2 GeoTIFFs (`anenberg_no2/`, figshare
  answers 403), POPSVS zips (`datasus_pop/POPSVS/`).

## Running and working rules
```bash
conda activate genomic-variants     # Snakemake 9
snakemake -n --use-conda            # after every Snakefile/config edit
snakemake --use-conda --cores 2
snakemake --use-conda reports/report.html   # report: on request only, not in rule all
```
- Machine: 15 GB RAM. Check numeric files with Python or `LC_ALL=C awk` (pt_BR locale misreads decimals).
- **Config edits are not tracked**: rebuild with `snakemake --use-conda <targets> --forcerun <rules>`, targets
  BEFORE `-R` / `--forcerun` (otherwise `-R` swallows the targets and `all` runs).
- In Snakemake 9 the code trigger of `script:` rules is the script mtime. With `--rerun-triggers mtime` a script edit
  does not trigger its rule: use `-R <rule>`. Temp outputs: rerun with `-R <rule>`.
- `--touch` only together with `--use-conda` (otherwise "software environment changed" on every touched job).
  Moved outputs lose provenance: rerun cheap rules and check identity (md5).
- Every rule has a `log:`; new steps are rules, never scripts run by hand.
- Figures: 300 dpi (`plot_style.DPI`); plot code inside `# <figure name="<stem>">` … `# </figure>`; colours from
  `scripts/mortality/plot_style.py`: `REGION_COLOURS` (N #8AC926, NE #FF595E, CW #FFCA3A, SE #1982C4, S #6A4C93;
  Brazil black) for regions, `PALETTE` for categories (men first, women second), `HEATMAP` (#1207A3 – white –
  #BB0103, `TwoSlopeNorm`, each arm scaled to its extreme; NA `HEATMAP_NA` grey) for diverging scales.
- **Map outline standard** (user, 2026-12-05): `scripts/geo/outline.py` `draw()` = no municipal borders (edges in their
  own fill colour to close hairline gaps), thin white state borders, thin black country outline. The altitude map
  adds a graticule (`maps.graticule_step`).
- New env instead of editing a shared one when only a few rules need a package (editing an env marks all its rules
  as changed).

## Exposome (done)
Census years 2000, 2010, 2022 (config `years`); sources without a census-year value use a ± 2-year window (PM2.5,
climate, fire, disasters, SINAN, SIA; vaccination 2008–2012) or the nearest edition; sources starting after 2000 leave
2000 empty. 8 layers `results/layer_<name>.tsv` + `_variables.tsv` (order in config `exposome.layers`); rule
`exposome_long` → `results/exposome_long.tsv` (84 variables, 1,235,505 values), `results/exposome_dictionary.tsv`
(one row per variable; source/note per year), `results/exposome_dictionary_years.tsv`.

| Layer | Content, source and decisions |
|---|---|
| `physical` | Latitude/longitude (mesh centroid), altitude mean/SD (WorldClim 2.1 30″, cells whose centre is inside; validated vs 338 INMET stations, Spearman 0.995); climate from **BR-DWGD** v3.2.4 monthly (`$DATA/br_dwgd/`, read with h5py from the zip; area-weighted zonal mean, 10 × 10 sub-points, `scripts/climate/zonal.py`): temperature ((Tmax+Tmin)/2, ~1.2 °C above hourly means), tmax, tmin, temperature_range (warmest − coldest month, my reading of "amplitude térmica"), humidity, radiation, rainfall, dry_months (< 60 mm); window means + `_normal` 1991–2020 (user choice). brclimr rejected (old version). |
| `socioeconomic` | **2000/2010 Atlas DH (Ipeadata), 2022 Census 2022 SIDRA** (user decision; differences documented, not harmonised). Equivalences: illiteracy 15+ (10135), primary/higher 25+ (10061), crowding (9940), agriculture/mining/manufacturing work (10262, 14+), income (10295, deflated IPCA Jul 2022 → Aug 2010, 0.4854), formal work 2022 = social-security contributors (10266), poverty 2022 = ≤ 1/4 MW + no income (10296), garbage 2022 = all households (9541; Atlas = urban); 2022 water (6909) and sewage (7555) separate, joint indicator only 2000/2010; Gini and urban population empty in 2022; life expectancy is an outcome, not exposome. Demography from POPSVS: density (over the **official IBGE area**, `data/municipality_area.tsv`: the `minima` mesh shrinks small municipalities), aged_65_plus, dependency_ratio, sex_ratio. |
| `ethnicity` | 5 IBGE colour-or-race shares (user: no black+brown, no quilombola). 2000 = SIDRA 136 (sample), 2010 and 2022 = 9605 (universe; 136's 2010 sample differs up to 12 points). 2010 Asian overcount noted in the dictionary. |
| `health_supply` | **CNES July 2010/2022** (FTP, types LT PF EP EQ HB; aggregates only, PF personal columns never written): beds, SUS beds, ICU beds (codes incl. 51–52 COVID ICU; 64–66, 92–96 are not ICU), doctors (CBO 2231 in 2010, 225x in 2022), nurses, CT, MRI, mammographs, ESF coverage, distances (centroids) to ICU / CT / CACON-UNACON; DF administrative regions → 530010. SIA via TabNet by residence (`sia/cnv/qbbr.def`): SUS mammograms (women 50–69) and Pap smears (25–64) per woman/yr. SI-PNI vaccination coverage 2010 only (mean of 5 vaccines; DF pitfalls in the history). |
| `nutrition` | SISVAN adults 20–59: obesity (BMI ≥ 30, empty when < 30 assessed) and coverage, 2010/2022 (2022 sample broader: e-SUS APS). |
| `environment` | PM2.5 (ACAG SatPM V6.GL.03, S3), NO2 (Anenberg 1 km; 2022 = 2018–2020; nodata −999 and NaN), fire hotspots per 100 km²/yr (INPE reference satellite from 2003, 2000 empty), MapBiomas Collection 11 land use (7 groups; no Fernando de Noronha row). |
| `pesticides` | Censo Agro 2006 → 2010, 2017 → 2022 (share of establishments using pesticides, density); SINAN IEXO confirmed poisonings per 100k (agricultural 02, all 02–05; 2023–2024 from `PRELIM`). **SISAGUA pesticides NOT used** (user, after `results/pesticide_sources_comparison.tsv`: detections are lab artefacts); SISAGUA nitrate undecided. |
| `hazards` | Atlas Digital de Desastres (drought, hydrological, meteorological records/yr; displaced per 1,000); SPEI-12 + severe-drought months (BR-DWGD pr − ETo; generalized logistic with unbiased L-moments, as R SPEI ≥ 1.7); TX90p and days > 35 °C (daily BR-DWGD Tmax, municipal mean series; caveat: > 150 TX90p days/yr on the NE coast from low variability and input breaks, not corrected). |

Other pitfalls: SIM 1996–1998 codes Rio de Janeiro residents by administrative region 3345xx → 330455; DATASUS DF
regions → 530010 everywhere; `download_datasus_ftp.py` / `download_http.py` check sizes; dBase reader shared in
`scripts/development/dbc_reader.py` (CNES and SIM scripts keep their own copy).

**Removed 2026-12-07 (user: "remova dos resultados dados de ivs e ibp. remova dados de nascimento"):** layers `ivs`
(IPEA IVS + 3 dimensions) and `ibp` (CIDACS deprivation index): config blocks, rules, scripts, `results/layer_{ivs,ibp}*`;
they were not mapped variables, so every analysis is unchanged (death ExWAS md5-identical after a rerun; the other
downstream outputs were `--touch`ed; `exposome_long` / `exposome_census_mean` differ only by the 5 removed variables).
Births: config `sinasc` / `births`, rules `download_sinasc`, `sinasc_births*`, `birth_outcomes`, `plot_birth_outcomes`,
`exwas_other_change`, `plot_exwas_other_change`, `scripts/births/`, `data|results|plots/births/`. The raw downloads in
`$DATA` (`ipea_ivs/`, `cidacs_ibp/`, `datasus_sinasc/`) were NOT deleted. Everything is in git before commit of that day
(last with them: 0c8c046). `exwas_outcomes_change.py` / `plot_outcomes_change.py` keep the generic `params.settings`.

### Maps and analyses of the exposome
- **Mapped variables = the analysis set** (user, 2026-12-05): `scripts/exposome/map_variables.py` (from `maps.grids`
  + `maps.correlation.extra` altitude): 28 / 39 / 36 with values in 2000 / 2010 / 2022. Analyses on all 89 variables
  were removed.
- Grid maps: rule `plot_grid_map` (`scripts/exposome/plot_grid_map.py`, classes in `grid_classes.py`) →
  `plots/<grid>_municipality_map.png`, rows = census years; sets in config `maps.grids`: climate (continuous),
  socioeconomic (income, poverty, garbage, water/sewage), education (illiteracy, primary, higher), demography (65+,
  density, formal work, urban population, predominant colour or race), health (beds, vaccination, obesity, Pap,
  mammography; 2010/2022), health_access (doctors, distances), land_use, air (PM2.5 continuous, NO2, fire, poisoning).
  Plus `plots/altitude_municipality_map.png` (fixed classes `maps.altitude_breaks`).
- Map conventions (user decisions): **quintile classes everywhere except PM2.5 and climate**, cut points pooled over
  the rows; zero class + quintiles of positives when many zeros (beds, distances, agriculture, mining, poisoning);
  ColorBrewer Blues for classes; continuous = HEATMAP with white = Brazil's population-weighted mean over the rows
  (area-weighted for land use and fire); grey panel "not available in <year>". Column options: `layer`, `quantiles`,
  `zero_class`, `zero_label`, `weight: area`, `scale: log`, `label`, `predominant` + `labels`.
- `results/maps_data.xlsx` (rule `maps_data_excel`): one sheet per census year + time-invariant, names, values and
  `<variable>_class`; new grid columns are added automatically.
- Correlations (rule `maps_correlation_matrix`): **two periods, not one matrix per census year** (user 2026-12-07:
  "use apenas os dois períodos das análises final e inicial"): config `maps.correlation.periods` {"2000-2010": [2000,
  2010] (mean, as the ExWAS exposome), "2022": [2022]}; final = 2022 census (my reading, confirmed by the user 2026-12-07: "pode manter 2022 como período final"). Column `year` =
  period label (read as str); Snakefile `CORR_PERIODS`. 39 / 36 variables, 741 / 630 pairs, spatial q < 0.05: 70 / 52.
  Spearman pairwise complete, Dutilleul n_eff (Moran's I of ranks, 20
  equal-frequency distance classes), BH over the mapped pairs of each period → `results/maps_correlation_matrix.tsv`;
  figures `plots/maps_correlation_{2000-2010,2022}.png` (lower triangle, bold = spatial q < 0.05, * = also |ρ| ≥ 0.1, user
  request) + `results/maps_correlation.tsv` + `.xlsx`. Big all-variable heatmaps were removed (unreadable).
- MFA (rule `maps_mfa`, helpers `weighted_pca.py`; config `maps.mfa`): groups = map sets (Altitude merged into
  "Climate and altitude"), weighted ranks, sqrt(population) weights, iterative PCA imputation, race_brown
  supplementary, total / between / within states, signs from the 2010 total. User: the MFA is only to see how
  municipalities and states separate over the census years → figures ONLY `plots/maps_mfa_groups.png` and
  `plots/maps_mfa_scores_2d.png` (3 × 3, Dim 1 × Dim 2). PCA removed. Between-state inertia 49 / 41 / 42%.
- Population pyramids: `plots/population_pyramid_{year}.png` + `results/population_pyramids.tsv` (Brazil + regions,
  % of the area's population, Brazil outline on the region panels).

## Outcomes: neurodegenerative diseases
Aim (user): age is the main factor; test whether the exposome of EARLIER census years is associated with mortality
above the age-expected level. Code: `scripts/outcomes/` (generic), config `outcomes`.
- Definitions: dementia (F00–F03, G30, G31), alzheimer (G30), parkinson (G20) as underlying cause;
  `dementia_any_mention` = F01, F02, F03, G31.0/.1/.8 on any certificate line, deaths with G30/F00 anywhere left out
  (my reading of "except confirmed Alzheimer"). Multiple-cause counts: rules `sim_multiple_cause_year` /
  `sim_multiple_cause` → `data/neurodegenerative_diseases/deaths_multiple_cause.tsv.gz`.
- `observed_expected.py`: E = national sex × age rates of each period × POPSVS person-years; EB Poisson–gamma SMR
  (national prior); % ill-defined (R00–R99) as registration adjuster; annual O/E too. Periods: maps
  **2000–2010, 2015–2019** = the change ExWAS periods (user 2026-12-06: "mesmos intervalos de tempo (dois períodos)"; before
  2000–04, 2005–14, 2015–19; stop before COVID; POPSVS starts 2000; 1996 lacks the 1997
  municipalities); change 2000–2010 → 2015–2024; annual 2000–2024.
- `plots/neurodegenerative_diseases/outcome_smr_map.png`: EB SMR quintiles per outcome × period (cut points per
  outcome × period; `results/.../outcome_smr_quintiles.tsv`).
- **Change ExWAS only** (user 2026-12-06: "os resultados de mudança fazem mais sentido que os de tendência"; the
  conditional Poisson trend model, its figures and `trend_unit` were removed, code in git before commit of that day).
  Periods (user 2026-12-06): deaths **2000–2010 → 2015–2019** (tried 2000–05 → 2015–24 and 2000–05 → 2015–19; final cut before COVID), admissions **2008–2010 → 2015–2019**, births unchanged
  2012–16 → 2020–24. **Exposome = mean of the 2000 and 2010 censuses** (user 2026-12-06, after a test outside the
  repo: log RR correlation 0.96–0.997 with each census year): rule `exposome_census_mean` (`scripts/exposome/census_mean.py`,
  config `outcomes.exwas.exposome_means` {"2000-2010": [2000, 2010]}, `exposome_years: ["2000-2010"]` = labels, read as
  strings) → `results/exposome_census_mean{,_variables}.tsv`; one ExWAS column per outcome (heatmap cells widened).
  My choice: variables with only one year (23: health supply/access, fire, pesticides, SISVAN, vaccination =
  2010) keep that value. Used by every ExWAS (deaths, admissions, sex); NOT by the SMR by fifth (each period
  keeps its census year, my choice: a mean would put the 2010 census into 2000–04). `exwas_outcomes_change.py`: binomial change model, adjusted for % ill-defined + state, SE clustered by state, BH within outcome × year,
  marked q < 0.05 and RR ≥ 1.1 / ≤ 1/1.1; exposome 2000 and 2010 (mapped variables, coverage ≥ 0.9, log1p if
  |skew| > 2). **Without the initial-level adjustment** (user, `outcomes.change.baseline: [no]`). Fixed bugs: BH over
  converged models only; exposure models start from the null estimates (degenerate alpha 0 optimum).
- Results: SMR gradient S/SE > 1, N/NE ≪ 1, narrowing over time (dementia North 0.19 → 0.33 → 0.48). Change
  (2000–10 → 2015–19, mean exposome): dementia / Alzheimer poverty RR 1.38 / 1.51, illiteracy 1.33 / 1.43, sanitation
  1.35 / 1.42, garbage 0.73 / 0.69, formal work 0.83 / 0.79; marked Alzheimer 13, dementia 11, epilepsy 15
  (illiteracy 0.82), Parkinson / MS 0. Sex heterogeneity 0. Admissions (2008–10 → 2015–19, mean exposome): dementia / Alzheimer poverty 2.5 / 2.6,
  sanitation 2.9 / 3.3; Parkinson poverty 1.4; MS race_brown 1.9 / white 0.51; stroke, any-mention nothing. Admissions sex heterogeneity 0.
- Removed by the user: cross-sectional ExWAS of the final period; Census 2022 mental-function difficulty (the census
  has no memory item; post-COVID, unreliable).
- **Descriptive analyses (2026-12-06, user-chosen order from the to-do list).** All read `outcomes.definitions`;
  rules and config keys below. Reading common to all: the rise and the socioeconomic gradients are mostly
  registration / diagnosis catch-up (ill-defined causes fall in mirror), with competing mortality in poorer places.
  - *ASR + joinpoint* (`outcome_asr`, `outcome_joinpoint`, `plot_outcome_joinpoint`; `outcomes.asr`, `.joinpoint`):
    Segi ASR 2000–2024, Brazil + regions × sex, plus 60+ truncated ASR and reference series ill-defined / all causes
    (my choices). Deaths summed by state in chunks (memory); xx0000 count for their state; unknown age out, unknown
    sex only in "all". Joinpoint BIC ≤ 4, scenarios pre-COVID / without 2020–22. Dementia ASR 1.55 → 9.29 /100k (AAPC
    +7.8%; APC 14.9 → 10.1 → 4.2%, joinpoints 2006, 2010), Alzheimer +8.9, Parkinson +4.0, any-mention +5.6; N/NE
    11–15% vs SE 6%; ill-defined −5.7%. COVID scenarios barely change the AAPC.
  - *APC* (`download_population_projection`, `population_projection_state`, `sim_outcomes_state_age{_year,}`,
    `outcome_apc`, `plot_outcome_apc`; `population_projection`, `outcomes.apc`): POPSVS stops at 80+ (~75% of dementia
    deaths), so (user choice) IBGE projections rev. 2024 by state to 90+ (= POPSVS at 60+, ratio 1.000) and SIM
    re-read by state to 90+. Ages 60–89 (71% of dementia deaths), periods 2000–04 … 2020–24, cohorts 1915–1960; NCI
    estimable functions. Net drift dementia +5.4%/yr, Alzheimer +6.0, Parkinson +2.8, ill-defined −5.7; local drift
    rises with age (dementia 4.0 → 8.1%); N/NE ~10–11% vs SE 3.9%. Cohort RR includes the drift (identification).
  - *SMR by fifth* (`outcome_smr_by_fifth`, `plot_outcome_smr_by_fifth`; `outcomes.gradient`): income per capita and
    illiteracy, population-weighted fifths, national and within-region; period → census year at or before its
    start (my choice). Dementia SMR richest/poorest 11.1 (2000–10; was 24.9 for 2000–04) → 3.7 (2015–19); poorest-fifth ill-defined 24 →
    9%; persists within S/SE (~2), for Parkinson (3.3) and after the ill-defined adjustment (trend 1.31 → 1.26).
  - *Sex-stratified* (`outcome_observed_expected_sex`, `exwas_outcomes_change_sex` with wildcard sex,
    `outcome_sex_comparison`, `plot_outcome_sex_comparison`; `observed_expected.py` takes `params.sex`): no exposure
    differs between sexes (z test of log RR, BH); RR correlation 0.97–0.99 (dementia, Alzheimer); regional SMR alike.
    Female/male ASR: Alzheimer 1.11 → 1.25, dementia 1.00 → 1.19, Parkinson ~0.5; at 60–89 men ≈ women (female
    excess at 90+). Parkinson 2000–04 EB SMR constant (prior variance ~0) → NaN correlation.
- **Removed 2026-12-07 (user: "remova neurônio motor e huntington de todos os resultados atuais"):** motor_neuron
  (G12) and huntington (G10) left `outcomes.definitions`, `smr_maps`, `apc.series`, `diagnosis.ceaf_outcomes`. Every
  outcome analysis was rerun (59 jobs, `--forcerun` of the O/E, ASR, APC, `sih_admissions_cause`, CEAF rules): 90 tables
  identical once the two outcomes are dropped; concordance `q_corr` now over 10 outcomes. The raw extraction rules
  (`sim_certificate`, `ceaf_dispensing`, `sih_outcomes`, `sim_outcomes_state_age`) were NOT rerun (they read `$DATA`):
  their git-ignored data tables still hold the two series, unused; `ceaf_summary.tsv` and `sim_certificate_summary.tsv`
  had the rows dropped by hand (a rerun of those rules gives the same). Earlier notes on them: `CLAUDE.history.md`.
- **More neurological outcomes (user, 2026-12-06, commit ab36f26):**
  multiple_sclerosis (G35, comparator, not degenerative), vascular_dementia (F01),
  unspecified_dementia (F03), other_degenerative (G31) as underlying cause, run through every analysis above. SMR maps
  split (`outcomes.smr_maps`: `outcome_smr_map.png` + `outcome_smr_map_more.png`); tied EB quintiles (prior variance
  ~0) drawn grey. APC skips area × series with
  < `outcomes.apc.min_deaths` 1,000 deaths at 60–89 (my choice: a small North series gave 140%/yr). Results: AAPC
  MS −1.6% (only falling one), vascular +5.3, unspecified +4.2, other degenerative
  +6.0; South other_degenerative SMR 3.6 and unspecified dementia 0.20 in 2015–19 with a 2012–15 drop of South F03 =
  coding shift F03 → G31 in the South (not disease).
- **SUS admissions (SIH; user 2026-12-06, commit 1ff8984):** sources `sih` config, rules `download_sih` (script
  `download_datasus_ftp_dir.py`, case-insensitive names), `sih_admissions_year` → `data/sih_admissions/<year>.tsv.gz`
  (kept per year: 4–5 M cells/yr, merged table would not fit in RAM), `sih_admissions` (summary). My choices: 2008–2024,
  AIH type 1 only, competence year.
- **Death ↔ admission parity (user 2026-12-06: "tudo o que foi feito para óbito deve ser feito para admissão e vice
  versa").** Snakefile loop `for SRC in OUT_SOURCES` defines every outcome rule for `deaths` (old names / files) and
  `admissions` (rules `admissions_<rule>`, files via `opath()`: `admissions_<basename without outcome_>`;
  `outcome_ill_defined_annual` → `admissions_all_cause_annual`); scripts take `params.source` and use
  `scripts/outcomes/source.py` (`load` = config `outcomes` with config `admissions` merged over it, `pairs` replaced
  whole; text dict; column renames smr↔sar, deaths↔admissions, ill_defined↔all_cause_oe). Admission inputs: rules
  `sih_outcomes_year` / `sih_outcomes` (re-read the dbc files: any mention = DIAG_SECUN + DIAGSEC1–9 from 2015 →
  break; state × age to 90+) and `sih_admissions_cause` (events table like the SIM one). My choices (config
  `admissions`): adjuster all-cause SUS O/E; map periods 2008–10, 2015–19 (= change periods, user 2026-12-06);
  ASR 2008–24, joinpoint ≤ 3 (scenarios ≤ 2, common window 2008–19); gradient pairs 2008–14→2000, 2015–19→2010; APC
  2010–24. Old `admissions_outcomes` / `plot_admissions` rules and their files removed; admission-only extra rule
  `admissions_hospital_outcomes` (in-hospital mortality, days, ICU, cost; matches the old numbers). Fixes: BH skips
  groups without converged models; (trend models, since removed, dropped states whose events all fall in one year) →
  death Huntington / vascular trend lost 1 municipality, RR ≤ 0.02% change,
  no marking changed; every other death output md5-identical. Results: SAR South highest (dementia 1.69 → 1.59), N/NE
  low, income gradient dementia 6.9 (2008–14); AAPC dementia −0.2, Alzheimer +4.9, Parkinson +0.1,
  MS +9.5, vascular −3.9; APC net drift dementia +0.7, Alzheimer +1.2, Parkinson −2.3; in-hospital mortality dementia
  5.0 → 8.5%; ExWAS as before (dementia/Alzheimer poverty etc.; MS race_brown 2.0); no sex heterogeneity.
- **Deaths and admissions share one outcome list (user 2026-12-06, "padronize"):** `outcomes.definitions` gained
  epilepsy (G40–G41) and stroke (I60–I64) as non-degenerative comparators; `admissions.definitions` is no longer in the
  config: the Snakefile sets it to every `outcomes.definitions` entry with `codes` (dementia_any_mention deaths-only:
  SIH tables keep only the main diagnosis). `smr_maps` has 3 stems (main / more / comparators: MS, epilepsy, stroke);
  admission maps follow them (`ADM_MAPS`). Old outcomes' results identical after the rerun. Deaths: epilepsy AAPC
  +3.5%, stroke −2.8%; stroke ExWAS ~nothing marked; epilepsy deaths rise faster in richer / urban municipalities
  (illiteracy, poverty RR ~0.8). Classification discussed with the user: neurodegenerative = G30, G20, G10, G12, G31;
  mixed = dementia, F03, any-mention; not = F01 (vascular), G35 (inflammatory demyelinating, CNS), epilepsy, stroke
  (cerebrovascular). User chose (2026-12-06) the `category` field (config `outcomes.categories`, each definition has `category`; rule `outcome_definitions` → `results/neurodegenerative_diseases/outcome_definitions.tsv`, checks the values); group folder name kept. ExWAS heatmaps (`plot_outcomes_change.py`, deaths and admissions) group the outcome columns by category (header band, wider gap); births ungrouped (no categories). Fixed: bracket lines widened the axes limits (blank band above the heatmaps).
- **Restriction + concordance (user 2026-12-06, "pode começar pela restrição e concordância"):** config
  `outcomes.exwas.restrict_ill_defined: [10, 5]` (my choice); `exwas_outcomes_change.py` params.restrict + input.quality
  (death registry, initial period of each source; main outputs md5-identical). Rules `{admissions_,}exwas_outcomes_change_restricted`
  / `plot_outcomes_change_restricted` (wildcard pct), `exwas_source_concordance` (`scripts/outcomes/source_concordance.py`,
  versions all / restricted_10 / restricted_5). Kept: deaths < 10% 2,296 munis (S 79%, NE 11%), < 5% 1,002;
  admissions (2008–10) < 10% 3,592. Results: poverty RR dementia / Alzheimer deaths 1.38 / 1.51 → 1.50 / 1.73 (< 10%)
  → 1.38 / 1.75 (< 5%); sanitation 1.35 / 1.42 → 1.74 / 2.00: the axis survives in well-registered places (not just
  ill-defined catch-up; specific certification / competing mortality still possible). Concordance deaths vs
  admissions (2026-12-07: summary has `p_corr` and BH `q_corr` over the outcomes of a version, written next to r in the
  panels, user request; rule now on `envs/timeseries.yaml` for scipy / statsmodels): dementia r 0.86, Alzheimer 0.89 (replicated 4 / 7: poverty, illiteracy, sanitation, formal work, + garbage,
  education for Alzheimer; none opposite), restricted 0.91 / 0.94; Parkinson 0.17, MS 0.06, stroke 0.07 (system-specific). Admission restricted CIs wide.
- **Control outcomes (user 2026-12-06, "faça" = negative controls):** config `outcomes.negative_controls` (my choices:
  ages 60+; all causes, defined causes (deaths only), IHD I20–I25, cancer C, injuries deaths V–Y / admissions S–T; +
  stroke). `observed_expected.py` gained `prefixes` / `exclude_prefixes` / `min_age` (select + describe) and
  `source.load` takes params.definitions; `sih_admissions_cause.py` takes params.codes/prefixes (rule
  `sih_admissions_cause_controls`). Rules `{admissions_,}outcome_observed_expected_controls`,
  `{admissions_,}exwas_outcomes_change_controls`, `exwas_negative_controls` (`scripts/outcomes/negative_controls.py`).
  All earlier neuro outputs md5-identical. Results: controls correlate with dementia (r 0.86–0.97 deaths, injuries
  0.60–0.70; admissions IHD/cancer 0.82–0.86, stroke −0.2) but log RR ratio 0.2–0.5; poverty deaths: dementia 1.38,
  Alzheimer 1.51, all causes 1.10, defined 1.11, IHD 1.16, cancer 1.14, stroke 1.12, injuries 1.08; admissions
  dementia 2.50, IHD 1.22, cancer 1.14. Reading: part generic convergence, most dementia-specific.
- **Non-linearity + variance explained (user 2026-12-06):** new `scripts/outcomes/change_design.py` (rebuilds the change
  design; exwas_outcomes_change.py untouched), `exwas_change_nonlinear.py` (cr spline df 4, quasi F, ΔQAIC > 10; curves
  vs median, cluster delta method), `exwas_change_variance.py` (beta-binomial rho with GLM mean fixed, my choice; R2 in
  sample / 10-fold / LOSO; missing exposures = mean in multi-exposure sets, my choice), `plot_exwas_change_followup.py`;
  config `outcomes.nonlinear` (df 4, delta_qaic 10, curve_outcomes dementia, alzheimer), `outcomes.variance_explained`
  (folds 10, seed 20261206). Results: deaths most exposures non-linear (power); socioeconomic curves plateau above P75
  (linear overstates the extreme), income strong on spline (1.30 → 0.64), rainfall U. Variance deaths dementia CV R2
  state+adj 0.51, exposome 0.55, all 0.59, LOSO 0.50; Alzheimer 0.49 / 0.57 / 0.60; admissions dementia all 0.13,
  Alzheimer ~0, LOSO < 0; rare outcomes overfit (negative R2, figure cuts at −0.4).
- **Mixtures (user 2026-12-06, "pode começar pelas misturas"):** `scripts/outcomes/exwas_change_mixtures.py` (linear
  qgcomp without bootstrap in the change model, quartiles, complete cases; my choices: sets and `reverse` orientation
  in config `outcomes.mixtures`), rules `{admissions_,}exwas_change_mixtures{,_controls}` (controls via
  params.definitions), `exwas_mixtures_summary` (`plot_exwas_mixtures.py`). Results: socioeconomic psi deaths dementia
  1.29, Alzheimer 1.37, Parkinson 1.02, stroke 1.08, controls 1.06–1.15; admissions 1.95 / 1.73, controls 1.08–1.20;
  health care 1.22 / 1.24; environment 0.80 / 0.69 (collinear with deprivation); whole exposome unstable; weights
  unstable between sources.
- **Diagnosis / certification data (user 2026-12-06, "busque os novos dados", "analise os novos dados"):** CEAF drug
  dispensing = SIA APAC-medication files AM<UF><yymm> 2008-2024 (`$DATA/datasus_sia_am`, 16 GB; rule `download_sia_am`
  with manifest, 2-6 state-months missing per year on the FTP; `ceaf_dispensing{_year,}`, scripts/pharmacy/; merge
  streamed per file for memory) and SIM certificate fields (rules `sim_certificate{_year,}`: place, certifier,
  assistance, autopsy by municipality; lines A-D/II codes by state; lines blank 1996-97). Analyses `ceaf_treatment`,
  `certificate_analysis`, `exwas_change_diagnosis` (config `outcomes.diagnosis`, my choices: CEAF periods 2010-12 /
  2015-19, ages 60+, income fifths 2010). Results: CEAF treatment ratio has the SAME income gradient as deaths
  (Alzheimer poorest fifth 0.18 vs deaths 0.42; deaths per treated 2.3 in the poorest fifth, ~0.9 elsewhere);
  municipal rho CEAF vs deaths 0.53-0.58, vs admissions 0.08-0.18. Adjusting the death change ExWAS for the CEAF ratio
  shrinks log RR by ~25% (Alzheimer poverty 1.51 -> 1.43, marked 13 -> 9; dementia 1.38 -> 1.31, 11 -> 7); initial CEAF
  ratio RR 0.86 (more treated in 2010-12 = smaller later rise); certificate covariates change nothing. Certificates:
  Alzheimer line A = sepsis A41 22%, respiratory failure J96 19%; home deaths 57% (poorest fifth) vs 22% (richest).
  CEAF rate series fixed 2026-12-07 (population was cut at the last period; now 2008-2024, other outputs
  md5-identical): Alzheimer treated per 100k aged 60+ peaks 361 in 2012, falls to 218 in 2024 (treated ~75k/yr flat
  while 60+ grows); Parkinson flat ~110; MS 7.5 (2018) -> 10.6.
- **Person-level risk model (user 2026-12-07: "modelo de predição a nível de pessoa baseado no exposoma do município
  de moradia", "comece a nova análise"):** rules `risk_model` (`scripts/outcomes/risk_model.py`, env timeseries, ~7 min)
  and `plot_risk_model`; config `outcomes.prediction`. Poisson on municipality × sex × age cells (= person-level model
  with only age, sex and municipality as predictors), offset = national sex × age rate × person-years; predictor sets
  age_sex / state / exposome (39 mapped variables, 2000-2010 mean, missing = mean) / exposome_state /
  exposome_interactions (× sex, × age 80+); validation in sample, 10-fold CV by municipality, leave one state out,
  temporal (RR from 2010-14 applied to 2015-19); lifetime and 10-year risks from a period life table with competing
  mortality (all-cause exposome model), 80+ open. **My choices:** outcomes dementia, Alzheimer, Parkinson; fit
  2015-2019; ages 40+; risks from the pure exposome model (no state effects); map at age 60. Outputs
  `results/.../risk_model_{performance,calibration,coefficients,percentiles,municipality}.tsv`,
  `data/.../risk_model_municipality.tsv.gz` (git-ignored), `plots/.../risk_model_{performance,risks,map}.png`; in
  the report and README since 2026-12-07 (user: "adicione o modelo de predição ao report e ao readme"). Results: overall AUC is almost all age (dementia 0.950 age + sex -> 0.955 with the
  exposome); among people of the same age and sex the exposome AUC is 0.61 / 0.60 / 0.60 (CV; dementia / Alzheimer /
  Parkinson), leave one state out 0.59; municipal deviance explained CV 0.52 / 0.52 / 0.30 (state alone 0.22 / 0.21 /
  0.04), temporal 0.54 / 0.48 / 0.31; calibration slope CV 0.91 / 0.95 / 0.94, temporal 0.76 / 0.73 / 0.87. Lifetime
  risk at 60, women: dementia national 4.4%, P5 / P50 / P95 of municipalities 1.2 / 3.0 / 6.1%; Alzheimer 3.6% (1.0 /
  2.6 / 5.1); Parkinson men 0.55% (0.21 / 0.38 / 0.69). Reading: predicts CERTIFIED death (certification and
  diagnosis as much as disease); ecological predictors, not individual risk factors; coefficients collinear (race
  shares: white RR 3.1, CI 1.9-5.2), not interpretable one by one.
- **ON HOLD:** regional BYM2 ExWAS with access adjustment, branch `outcome-region-bym2` (not run; user wants a simpler
  approach).
- Other possible sources: cohorts ELSI / ELSA (formal access). (CEAF and SIH are done.)

## To do (user has not chosen yet; my suggested order, proposed to the user 2026-12-07)
Done from the earlier list: splines, variance explained, mixtures, restriction, concordance, controls, CEAF drugs,
certificate lines (immediate cause).
1. Seasonality of the neurodegenerative deaths (month of death: needs a new SIM extract with the month; cancer STL
   script in git 5b7073a).
2. Risk model: possible extensions (admissions, more outcomes, 90+ ages).
3. Other outcome groups: all causes / cause groups, SINAN.
4. SISAGUA nitrate as an exposome variable (undecided).
5. Check whether the CEAF state-months missing on the FTP (2-6 per year) weigh more on recent years (the Alzheimer
   treated rate falls after 2012).
Cancer scripts reusable from git 5b7073a: `age_standardised_rates.py`, `joinpoint.py`, `apc_model.py`,
`asr_by_income.py`, `exwas_nonlinear.py`, `variance_explained.py`, …

## Report and README
- Rules `session_info` → `reports/sessionInfo.txt` and `report` (`scripts/report/report.py`) →
  `reports/report.html`; **not in `rule all`**. Figures embedded as copies reduced to 2,000 px + 256 colours (11 MB);
  every number computed from the tables; new figures or analyses need an edit of `report.py` (and of the `report`
  rule inputs). Published at `https://arlindomatias.github.io/brazil-exposome/reports/report.html` (`.nojekyll`).
- README (rewritten 2026-12-06, updated the same day with ASR/joinpoint, APC, SMR by fifth, sex-stratified): atlas,
  map sets, neurodegenerative section, atlas-only sources table, methods, Running, condensed archived cancer section
  linking to the full old README (commit 861fe36).
- **Report rebuilt 2026-12-06 (user: "depois atualiza o report")** with every outcome analysis: deaths + admissions
  maps, ASR/joinpoint, APC, fifths, sex, change ExWAS, the six robustness checks (restriction, concordance, controls,
  mixtures, non-linearity, variance), in-hospital outcomes. Rule inputs: `outcome_tables` list + extended
  REPORT_FIGURES and code list; 24 MB (was 11). Rebuild only when the user asks.
- `scripts/mortality/report.py`, `session_info.py` and many other cancer scripts in `scripts/` are leftovers of the
  archived project (unused; `scripts/mortality/plot_style.py` IS used).

## Archived: cancer mortality (proof of concept, 2026-12-03 → 2026-12-05)
SIM cancer deaths (C00–C97) from a hand-built SQLite (`$DATA/datasus_sim/sim_cancer.db`, `scripts/sim/`), with ASR,
joinpoint, STL, APC, Painel-Oncologia, ExWAS (NB, BYM2/INLA), qgcomp, BKMR, replication, variance explained. Only
`data/cancer/` remains; everything else in git: full version 5b7073a, Snakefile 1b7d09e. Notes and results in
`CLAUDE.history.md` ("Cancer mortality and exposome").

## Standard layout

Checked with `/repo-standardize` on 2026-12-18 (backup: `~/backup-standardize-2026-12-18/`). Accepted exceptions: the two `.xlsx` in `results/` (user request). Personal paths removed from the report and the session files; nothing rerun.
