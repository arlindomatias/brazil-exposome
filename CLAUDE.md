# brazil-exposome repository

**A municipal exposome atlas of Brazil** (5,570 municipalities, census years 2000, 2010, 2022) linked to DATASUS
health outcomes. One Snakemake workflow at the root. Renamed from `time-series` on 2026-12-05: the old GitHub name only
redirects, never `gh repo delete` it. Current outcome group: **neurodegenerative diseases** (SIM deaths + SIH admissions).

Results are in the README (headlines), the report and the tables. This file keeps rules, decisions and pitfalls. The
longer version, with intermediate numbers, is `CLAUDE.md` at commit e7e2899.

## Goal and working mode
- Goal (user): an atlas other researchers can consult, linking the exposome to many DATASUS outcomes. Exposome layers
  stay outcome-agnostic (outcome-specific adjusters are not layers). Outcome code is generic and config-driven.
- **Exploration mode** (user, 2026-12-04): record decisions here. Edit the README and rebuild the report only when
  asked. Exception: update the README "Data sources" tables whenever a source is added.
- Commit and push each step (message ends with the Co-Authored-By line).
- When a choice is mine (not the user's), tell the user and record it as "my choice".

## Layout (user, 2026-12-05; exception to the global multi-project standard: ONE project at the root)
- `Snakefile`, `config.yaml` (every dataset-specific setting), `envs/` (each with a `*.linux-64.pin.txt`),
  `scripts/<role>/`, `reports/`, `cache/` (API downloads), `logs/`. New top-level folders are fine when justified.
- **Exposome at the roots of `data/`, `results/`, `plots/`; one sub-folder per outcome group** (logs too).
- **Analyses read the repository, never `$DATA`** (user: repo on NVMe, `$DATA` on a mechanical HD). Only
  build/aggregation rules read `$DATA`. Shared analysis copies, rebuilt from it:
  - `data/population_municipality_sex_age.tsv.gz`: POPSVS 2000–2024, 5-year groups, 80+ open;
  - `data/deaths_municipality_sex_age_cause.tsv.gz`: SIM 1996–2024, 3-character cause; sex 0 = unknown, empty age = unknown;
  - `data/population_uf_sex_age_projection.tsv` (IBGE, versioned) and
    `data/neurodegenerative_diseases/deaths_state_sex_age.tsv.gz`: by state, ages to 90+, APC only.
- Versioned: tables, `plots/`, and two workbooks (`results/maps_data.xlsx`, `results/maps_correlation.xlsx`:
  user-requested exceptions to "results = TSV only"). Git-ignored: `logs/`, `cache/`, `/data/**/*.tsv.gz`, temp folders.
- Manual downloads (no rule): Anenberg NO2 GeoTIFFs (`anenberg_no2/`, figshare answers 403), POPSVS zips
  (`datasus_pop/POPSVS/`).
- Many scripts are unused leftovers of the cancer project (e.g. `scripts/mortality/report.py`, `session_info.py`).
  `scripts/mortality/plot_style.py` IS used.

## Running and working rules
```bash
conda activate genomic-variants     # Snakemake 9
snakemake -n --use-conda            # after every Snakefile/config edit
snakemake --use-conda --cores 2
snakemake --use-conda reports/report.html   # on request only, not in rule all
```
- Machine: 15 GB RAM. Check numeric files with Python or `LC_ALL=C awk` (pt_BR locale misreads decimals).
- **Config edits are not tracked**: `snakemake --use-conda <targets> --forcerun <rules>`, targets BEFORE `-R` /
  `--forcerun` (otherwise the flag swallows them and `all` runs).
- The code trigger of `script:` rules is the script mtime. With `--rerun-triggers mtime` a script edit does not trigger
  its rule: use `-R <rule>`. Same for temp outputs.
- `--touch` only with `--use-conda` (otherwise "software environment changed" on every touched job). Moved outputs lose
  provenance: rerun cheap rules and check identity (md5).
- Every rule has a `log:`. New steps are rules, never scripts run by hand.
- New env instead of editing a shared one when only a few rules need a package (an edit marks all its rules as changed).
- Figures: 300 dpi (`plot_style.DPI`); plot code inside `# <figure name="<stem>">` … `# </figure>`; colours from
  `scripts/mortality/plot_style.py`: `REGION_COLOURS` (Brazil black), `PALETTE` for categories (men first, women
  second), `HEATMAP` for diverging scales (`TwoSlopeNorm`, each arm scaled to its extreme; NA grey).
- **Map outline standard** (user): `scripts/geo/outline.py` `draw()` = no municipal borders (edges in their own fill
  colour), thin white state borders, thin black country outline. The altitude map adds a graticule.

## Exposome (done)
Sources without a census-year value use a ± 2-year window or the nearest edition; sources starting after 2000 leave 2000
empty. 8 layers `results/layer_<name>.tsv` + `_variables.tsv` (order in config `exposome.layers`); rule `exposome_long` →
`results/exposome_long.tsv` (84 variables) and the two dictionaries.

| Layer | Decisions and pitfalls |
|---|---|
| `physical` | WorldClim altitude (cells whose centre is inside). Climate = BR-DWGD monthly, read with h5py from the zip, area-weighted (`scripts/climate/zonal.py`), window means + `_normal` 1991–2020 (user). temperature = (Tmax+Tmin)/2, ~1.2 °C above hourly means; temperature_range = warmest − coldest month (my reading of "amplitude térmica"). brclimr rejected (old version). |
| `socioeconomic` | **2000/2010 Atlas DH, 2022 Census SIDRA** (user; differences documented, not harmonised). SIDRA tables: illiteracy 10135, education 10061, crowding 9940, occupation 10262 (14+), income 10295 (IPCA deflator 0.4854), formal work 10266 (social-security contributors), poverty 10296 (≤ 1/4 MW + no income), garbage 9541 (all households; Atlas = urban), water 6909, sewage 7555 (joint indicator only 2000/2010). Gini and urban population empty in 2022. Life expectancy is an outcome, not exposome. Density uses the **official IBGE area** (`data/municipality_area.tsv`): the `minima` mesh shrinks small municipalities. |
| `ethnicity` | 5 IBGE shares (user: no black+brown, no quilombola). 2000 = SIDRA 136 (sample); 2010, 2022 = 9605 (universe; 136's 2010 sample differs up to 12 points). Asian overcount in 2010. |
| `health_supply` | CNES July 2010/2022; aggregates only, PF personal columns never written. ICU codes incl. 51–52 (COVID); 64–66, 92–96 are not ICU. Doctors = CBO 2231 in 2010, 225x in 2022. Screening = SIA via TabNet by residence (`sia/cnv/qbbr.def`). SI-PNI vaccination 2010 only (mean of 5 vaccines). |
| `nutrition` | SISVAN adults 20–59; obesity empty when < 30 assessed; 2022 sample broader (e-SUS APS). |
| `environment` | PM2.5 ACAG; NO2 Anenberg (2022 = 2018–2020; nodata −999 and NaN); fire = INPE reference satellite from 2003; MapBiomas Collection 11 (no Fernando de Noronha row). |
| `pesticides` | Censo Agro 2006 → 2010, 2017 → 2022; SINAN IEXO confirmed (2023–2024 from `PRELIM`). **SISAGUA pesticides NOT used** (user: detections are lab artefacts, `results/pesticide_sources_comparison.tsv`); SISAGUA nitrate undecided. |
| `hazards` | Disaster records and displaced (S2iD); SPEI-12 (generalized logistic, unbiased L-moments); TX90p and days > 35 °C (> 150 TX90p days/yr on the NE coast: low variability and input breaks, not corrected). |

Code pitfalls: SIM 1996–1998 codes Rio de Janeiro residents by administrative region 3345xx → 330455; DATASUS DF regions
→ 530010 everywhere. The dBase reader is `scripts/development/dbc_reader.py` (CNES and SIM scripts keep their own copy).

### Maps and analyses
- **Mapped variables = the analysis set** (user): `scripts/exposome/map_variables.py`, from config `maps.grids` +
  altitude; 28 / 39 / 36 variables in 2000 / 2010 / 2022.
- Maps (user): **quintiles pooled over the years, except PM2.5 and climate** (continuous, white = Brazil's weighted mean);
  zero class + quintiles of the positives when many zeros; ColorBrewer Blues; grey panel when a year is not available.
  New grid columns enter `maps_data.xlsx` automatically.
- Correlations: **two periods** (user, 2026-12-07), "2000-2010" (mean) and "2022"; `year` = period label, read as str.
  Spearman, Dutilleul n_eff, BH within period. Figure: bold = spatial q < 0.05, * = also |ρ| ≥ 0.1.
- MFA (user: only to see how municipalities and states separate over the census years): ONLY the figures
  `maps_mfa_groups.png` and `maps_mfa_scores_2d.png`. race_brown is supplementary.

## Outcomes: neurodegenerative diseases
Question (user): age is the main factor; is the exposome of EARLIER census years associated with mortality above the
age-expected level? Code in `scripts/outcomes/`, config `outcomes` and `admissions`.

**Definitions and structure**
- Outcomes and `category` are in `outcomes.definitions` / `outcomes.categories` (user's classification:
  neurodegenerative, mixed, non-degenerative comparators). ExWAS heatmaps group the columns by category.
- `dementia_any_mention` = F01, F02, F03, G31.0/.1/.8 on any certificate line, without deaths that mention G30/F00
  (my reading of "except confirmed Alzheimer").
- **Death ↔ admission parity** (user: everything done for one is done for the other). The Snakefile loop
  `for SRC in OUT_SOURCES` defines each rule for both; admissions use rules `admissions_<rule>` and files via `opath()`.
  Scripts take `params.source` and use `source.py` (config `admissions` merged over `outcomes`, `pairs` replaced whole).
  The outcome list is shared: the Snakefile fills `admissions.definitions`.
- SIH, my choices: 2008–2024, AIH type 1, competence year; adjuster = all-cause SUS O/E; ASR 2008–24 with ≤ 3
  joinpoints; APC 2010–24. Tables stay per year (`data/sih_admissions/<year>.tsv.gz`: merged, they do not fit in RAM).
  Secondary diagnoses gain DIAGSEC1–9 in 2015, a break in the any-mention series.

**Periods and models** (user, 2026-12-06)
- Maps and change use the same two periods: deaths **2000–2010 → 2015–2019**, admissions **2008–2010 → 2015–2019**. They
  stop before COVID.
- **Change ExWAS only**: binomial change model, one exposure at a time, adjusted for % ill-defined (R00–R99) and state,
  SE clustered by state, BH within outcome; marked = q < 0.05 and RR ≥ 1.1 or ≤ 1/1.1. **No initial-level adjustment**
  (`outcomes.change.baseline: [no]`). The trend model and the cross-sectional ExWAS were removed.
- **Exposome = mean of the 2000 and 2010 censuses** (`exposome_census_mean`), in every ExWAS. My choices: variables with
  only one year keep it; the SMR by fifth uses the census year at or before each period's start.
- SMR = empirical Bayes Poisson–gamma; tied quintiles (prior variance ~0) are grey. APC skips series with < 1,000 deaths
  at 60–89 (my choice).
- APC uses IBGE projections by state to 90+ (user), because POPSVS stops at 80+ and ~75% of dementia deaths are there.
- Fixed bugs: BH over converged models only; exposure models start from the null estimates (degenerate alpha 0 optimum).

**Follow-up analyses** (settings in the config key; choices there are mine)

| Analysis | Config `outcomes.` | Script |
|---|---|---|
| Restriction to < 10% and < 5% ill-defined | `exwas.restrict_ill_defined` | `exwas_outcomes_change.py` |
| Death / admission concordance | | `source_concordance.py` |
| Control outcomes, ages 60+ | `negative_controls` | `negative_controls.py` |
| Splines, variance explained | `nonlinear`, `variance_explained` | `exwas_change_{nonlinear,variance}.py`, shared `change_design.py` |
| Mixtures (qgcomp) | `mixtures` | `exwas_change_mixtures.py` |
| CEAF drugs, certificates, diagnosis-adjusted ExWAS | `diagnosis` | `ceaf_treatment.py`, `exwas_change_diagnosis.py`, `scripts/pharmacy/` |
| Person-level risk model | `prediction` | `risk_model.py` |

**Reading**
- The rise and the socioeconomic gradients are largely registration and diagnosis catch-up, with competing mortality in
  poorer places. The gradient survives in well-registered municipalities and is stronger than in the control causes.
- Adjusting for CEAF treatment shrinks the log RRs by ~25%. Deaths and admissions agree for dementia and Alzheimer, not
  for Parkinson, MS or stroke.
- South, 2012–15: F03 falls while G31 rises. This is a coding shift, not disease.
- Mixture weights are unstable, and the whole-exposome mixture is not interpretable. Rare outcomes overfit.
- The risk model predicts CERTIFIED death. Its predictors are municipal and collinear: do not read the coefficients one
  by one.
- CEAF misses 2–6 state-months per year on the FTP.

**Removed by the user** (do not bring back unasked; code in git): layers `ivs` and `ibp`, births (SINASC) (last at
0c8c046); motor neuron disease (G12) and Huntington (G10); Census 2022 mental-function difficulty; PCA; all-variable
heatmaps and analyses on all variables. The git-ignored extracts in `data/` still hold G12 and G10, unused; the raw
downloads stay in `$DATA`.

**ON HOLD**: regional BYM2 ExWAS with access adjustment, branch `outcome-region-bym2` (not run; the user wants a simpler
approach).

## To do (proposed 2026-12-07; the user has not chosen yet)
1. Seasonality of the deaths (needs a new SIM extract with the month; STL script in git 5b7073a).
2. Risk model extensions: admissions, more outcomes, ages 90+.
3. Other outcome groups: all causes / cause groups, SINAN.
4. SISAGUA nitrate as an exposome variable.
5. Check whether missing CEAF state-months explain the fall in Alzheimer treatment after 2012.

Other possible sources: ELSI / ELSA cohorts (formal access).

## Report
- Rules `session_info` and `report` (`scripts/report/report.py`) → `reports/report.html`, **not in `rule all`**. Every
  number is computed from the tables. New figures or analyses need an edit of `report.py` and of the `report` rule inputs.
- Published at `https://arlindomatias.github.io/brazil-exposome/reports/report.html` (`.nojekyll`).

## Archived: cancer mortality (proof of concept, until 2026-12-05)
Only `data/cancer/`, `data/standard_population_segi.tsv` and `data/life_expectancy_municipality.tsv` remain. Everything
else is in git: full version 5b7073a (scripts reusable from there), Snakefile 1b7d09e, README 861fe36.

## Standard layout
Checked with `/repo-standardize` on 2026-12-18 (backup: `~/backup-standardize-2026-12-18/`). Accepted exceptions: the two
`.xlsx` in `results/` (user request).
