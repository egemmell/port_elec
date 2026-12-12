# breathe-hia-legacy (R) — port_elec

The **population-cell** version of the BREATHE health impact assessment (HIA)
pipeline, as used for the port electrification (`port_elec`) scenarios
before the move to person-level analysis in
`breathe-hia`. The scripts reproduce the earlier outputs;
only their layout follows `breathe-hia`.

In this version, people are grouped into **population cells** (home tract ×
age band × any sex/race strata) and each cell's mean concentration is used in
the HIA, rather than each person's own exposure. The scripts are specific
to `port_elec`, so all settings, including its scenario names, sources and
health outcome runs, are in `config.R` (there is no separate project file).

## Setup

Open `port_elec.Rproj` in RStudio, or `cd` to this folder before
running `Rscript`. All scripts are run from the repository root, and every
script starts with `source("config.R")`, which also sources the functions in
`R/`.

R packages: tidyverse (dplyr, tidyr, purrr, readr, stringr, tibble), sf,
arrow, httr, jsonlite, vroom, tigris, ggplot2, forcats, scales, patchwork,
leaflet, RColorBrewer;
matrixStats is optional (faster quantiles, same results).

## Where the data live

`data/` and `results/` are not in git (see `.gitignore`); the folders are kept
with `.gitkeep`. Raw inputs go in `data/raw/` (see [Raw inputs](#raw-inputs));
the scripts write to `data/processed/` and `results/`.

## Repository layout

```
breathe-hia-legacy/
├── config.R                    # all settings: study area, file paths, RRs, minimum ages,
│                               # exposure folders, prep timestamp, comparisons, sources, run_specs
├── R/                          # sourced by config.R
│   ├── download_cache.R        # cached_download(): download raw data once, keep a copy
│   ├── hia_common.R            # age_lookups, apply_min_age()
│   └── exposure_loaders.R      # load_population(), load_run(), load_comparison()
├── scripts/
│   ├── 00_geography/           # prepare_census_boundaries.R (run once)
│   ├── 01_population/          # prepare_pop_0_17_SEER.R (ALRI denominator)
│   ├── 02_baseline_outcomes/   # 8 cleaning scripts + combine_baseline_outcomes.R
│   ├── 03_exposure/            # prepare_exposure_population.R
│   ├── 04_hia/                 # baseline_burden.R, impact_analysis.R
│   ├── 05_sensitivity/         # sensitivity analyses (see its README)
│   ├── 06_visualizations/      # plot_burden_bars.R, plot_burden_forest.R (figures from the burden results)
│   └── tools/                  # compare_baseline_outcomes.R, compare_burden_outputs.R (reproducibility checks)
├── data/                       # NOT in git
└── results/                    # NOT in git
```

## Run order

| Step | Script | Writes |
|---|---|---|
| 0 | `scripts/00_geography/prepare_census_boundaries.R` (once) | `tl_/cb_{2018,2019,2020}_06_[sfba]tract_cleaned.shp`, `tl_2019_06_sfbacounty_cleaned.shp` |
| 1 | `scripts/01_population/prepare_pop_0_17_SEER.R` | `data/raw/population_data/pop_0_17_sex_race_county_2019.csv` |
| 2 | `scripts/02_baseline_outcomes/clean_*.R` (any order, after step 1) | one file per outcome in `data/processed/` (below) |
| 3 | `scripts/02_baseline_outcomes/combine_baseline_outcomes.R` | `data/processed/all_baseline_outcomes_imputed_10302026.csv` |
| 4 | `scripts/03_exposure/prepare_exposure_population.R` | `data/processed/port_elec/prep_<timestamp>_*` |
| 5a | `scripts/04_hia/baseline_burden.R` | `results/port_elec/burden_analysis/baseline_burden_*` |
| 5b | `scripts/04_hia/impact_analysis.R` | `results/port_elec/impact_analysis/impact_*` |
| 6 | `scripts/06_visualizations/plot_burden_bars.R` (after 5a) | `results/port_elec/burden_figures/burden_bars_*.png`, `.pdf` |
| 6 | `scripts/06_visualizations/plot_burden_forest.R` (after 5a) | `results/port_elec/burden_figures/burden_forest_categories_{cases,paf}.png`, `.pdf` |

After step 4, copy the timestamp it prints into `prep_ts` in `config.R` (both HIA scripts read it; it is set to
`20261031_0943`, the prep run behind the existing results).

`config.R` reads the 2019 SFBA tract file written in step 0, so step 0 must
be run before anything else.

### Baseline outcome cleaning scripts (step 2)

| Script | Outcome | Geography | Writes (`data/processed/`) |
|---|---|---|---|
| `clean_ac_mortality_tract_USALEEP.R` | All-cause mortality | tract | `ac_mortality_ct_tract_2020_USALEEP.csv` |
| `clean_ac_mortality_county_IHME.R` | All-cause mortality | county | `ac_mortality_county_2019_IHME.csv` |
| `clean_lcan_mortality_county_IHME.R` | Lung cancer mortality | county + state | `lcan_mortality_county_2019_IHME.csv` |
| `clean_ihd_mortality_CDC.R` | Ischemic heart disease mortality | county + state | `ihd_mortality_county_state_2019_CDC_imputed_10212026.csv` |
| `clean_asthma_prevalence_CHIS.R` | Current asthma prevalence, children and adults | county + state | `child_currentasthma_state_county_2021_2022_CHIS_imputed_10222026.csv`, `adult_currentasthma_state_county_2021_2022_CHIS_imputed_10222026.csv` |
| `clean_adult_asthma_prevalence_CDCPlaces.R` | Current asthma prevalence, adults | tract + county | `adult_currentasthma_ctract_county_2019_CDCPlaces.csv` |
| `prepare_pop_0_17_SEER.R` | Sex is recoded before the race "Total" rows are built, so race Total × Male / Female are labelled `Male` / `Female` (they were `"1"` / `"2"`, which left those 18 ALRI rates missing). The original ALRI output has these rates. |
| `clean_alri_county_HCAI.R` | Acute lower respiratory infection, children | county | `alri_county_2019_HCAi.csv` |
| `clean_asthma_incidence_GBD.R` | Asthma incidence, children and adults | state | `asthma_incidence_2019_IHMEGBD.csv` |

All file names are set once in `outcome_files` in `config.R`, which both the
cleaning scripts and `combine_baseline_outcomes.R` use.

## Where settings live

| Setting | Where |
|---|---|
| Study area (`sfba_fips`, `sfba_names`, ...), shared file paths | `config.R` |
| Relative risks (`rr_table`), `outcome_min_age`, `counterfactuals` | `config.R` |
| Age bands of each baseline-rate source (`age_lookups`) | `R/hia_common.R` |
| Exposure folder, runs, grid run, ActivitySim file, category file stems | `config.R` |
| Prep timestamp (`prep_ts`) | `config.R` |
| Comparisons (`comparison_pairs`, `comparison_sources`) | `config.R` |
| Burden runs and sources (`burden_runs`, `burden_sources`, `source_aliases`) | `config.R` |
| Health outcome runs (`run_specs`) | `config.R` |
| Monte Carlo draws (`n_sim`), `seed`, `chunk_size`, `write_cells` | top of each HIA script |

`run_specs`, `rr_table`, `age_lookups` and `apply_min_age()` were previously
copied in both HIA scripts; each now has one copy, shared by both. They were
checked to be identical to the originals.

## Comparing two baseline outcome files

`scripts/tools/compare_baseline_outcomes.R` compares two combined outcome
files, e.g. your original `all_baseline_outcomes_imputed_10302026.csv` and
one rebuilt with this repo. Set `file_a` and `file_b` at the top, or run
`Rscript scripts/tools/compare_baseline_outcomes.R <file_a> <file_b>`. Rows
are matched on outcome, source, geography, age, sex, race and year; it reports
rows only in one file, values that differ (numbers within a relative
tolerance of 1e-9), and writes the details to
`results/port_elec/comparisons/outcomes_<timestamp>/`.

## Comparing two sets of burden results

`scripts/tools/compare_burden_outputs.R` checks that `baseline_burden.R`
reproduces earlier results. Give it two all-scenarios totals files, or two
burden output folders (e.g. the old `data/output/port_elec/burden_analysis`
and `results/port_elec/burden_analysis`); in folder mode files are paired by
name with the run timestamp removed, and every output except the cell files
is compared. Rows are matched on transport run, scenario, run, pollutant and
any grouping column (county, tract, age, ...). Results are written to
`results/port_elec/comparisons/burden_<timestamp>/`.

## How the HIA works (step 5)

- **Population cells:** people are grouped by home tract × age band × any
  strata (sex and/or race, if the run uses them). The age bands are those of
  the run's baseline-rate source (`age_lookups`). Each cell's baseline rate
  comes from the tract itself (tract-level rates) or from the county or state
  it lies in (county- and state-level rates), so the rate geography does not
  split cells further. Person-level concentrations (`x` and `Δx` in the impact
  analysis, `x` above the counterfactual in the burden analysis) are averaged
  within each cell, and the HIA is computed on the cell means. In
  `impact_analysis.R`, `exact_cells <- TRUE` also splits cells by grid cell,
  which makes the result equal to a per-person calculation.
- **Baseline burden** (`baseline_burden.R`): cases attributable to each
  source's concentrations in the chosen transport run(s), above the
  counterfactual (0): `y = m × P × (1 − exp(−β × x))`.
- **Scenario impact** (`impact_analysis.R`): change in attributable cases
  between a reference and a test run, `ΔY = m × P × (1 − exp(−β × Δx))`, plus
  the attributable burden in each run and the percent change in it. Negative
  means fewer cases under the test run.
- **Uncertainty:** one normal β draw per simulation, shared by all cells; one
  lognormal rate draw per baseline-rate cell per simulation, shared by all
  tracts using it. Seeds come from `seed`, `run_id` and pollutant
  (`run_seed()`), so both scripts use the same draws for a run × pollutant.
- **Minimum age:** mortality outcomes are restricted to ages 15+.
- **Race fallback:** in race-stratified runs, people with no matching race get
  the Total rate.

Each script's header explains the model and outputs in full.

## Outputs

`results/port_elec/burden_analysis/`: `baseline_burden_<scenario>_<transport run>_<timestamp>_burden_{cells_long,totals,totals_wide,by_age,by_geo,by_rate_geo,by_county,by_race,by_sex}.csv`, plus `baseline_burden_all_scenarios_<timestamp>_burden_totals.csv`.

`results/port_elec/impact_analysis/`: `impact_<source>_<reference>_<test>_<timestamp>_impact_{cells_long,totals,totals_wide,by_age,by_geo,by_rate_geo,by_county}.csv`, plus `impact_all_comparisons_<timestamp>_totals.csv`.

File names and contents are as before. Only the folder changed, from
`data/output/port_elec/` to `results/port_elec/` (`results_root` in
`config.R`).

## Changes from the original scripts

Code was moved, not rewritten. Apart from paths, these are the only changes,
each made because the original could not run as written in a fresh checkout:

| Script | Change |
|---|---|
| `clean_ac_mortality_tract_USALEEP.R` | The pipe after `read_csv()` was commented out (`#\|>`), so `mutate()` ran on nothing. Restored. |
| `clean_asthma_incidence_GBD.R` | Added `library(readr)` (`read_csv` was used without it). |
| `clean_alri_county_HCAI.R` | The population file has `fips`, `sex_name`, `race_name`; the script selected `geoid`, `sex_grp`, `race_grp`. They are now renamed on read. **Check the result against your existing `alri_county_2019_HCAi.csv`.** |
| `prepare_census_boundaries.R` | Downloads the Census boundary files with tigris when they are not already in `data/raw/census_boundaries/` (same Census files). Added a step that writes `tl_2019_06_sfbacounty_cleaned.shp` with columns `COUNTYFP`, `NAME`. The ALRI and CHIS scripts read its first two columns as the county code and name, which the original function (GEOID / INTPTLAT / INTPTLON) did not produce. **If you still have the county file your outputs were made with, compare columns.** |
| `combine_baseline_outcomes.R` | Reads the IHD file as `..._CDC_imputed_10212026.csv` and the ALRI file as `..._HCAi.csv`, the names the cleaning scripts write (it read `..._CDC_imputed.csv` and `..._HCAI.csv`). |
| `clean_lcan_mortality_county_IHME.R` | Dropped a first read of the three input files whose result was overwritten. The QA message now expects 10 geographies (9 counties + California). |
| `clean_asthma_prevalence_CHIS.R`, `clean_adult_asthma_prevalence_CDCPlaces.R` | Download the API data once and save it in `data/raw/baseline_health_outcomes/` (`cached_download()`, `R/download_cache.R`); later runs read the saved copy. Values are saved and read back as text, which the scripts convert as before. |
| `R/exposure_loaders.R` | Calls `arrow::`, `dplyr::`, `tibble::` instead of attaching the packages, so `config.R` can source it. Tested to return identical results. |
| `baseline_burden.R` | Creates its output folder if missing. |

## Known quirks (kept, so outputs are unchanged)

- **IHD label for one cell:** the original combined file labels San
  Francisco, 85+, male, American Indian / Alaska Native (non-Hispanic) as
  imputed from the state rate; the current IHD script labels it "not imputed
  (no population)". Values are the same (`q_flag` 3, no rate), and
  `impute_src` is not used by the HIA.
- **ALRI `<11` counts** are set to 10.
- **CDC PLACES county endpoint** still has the note "replace with 2021 county
  endpoint". Adult asthma runs (`run_04`–`run_09s`) are off in `run_specs`.

## Raw inputs

Place these in `data/raw/` (names as set at the top of each script):

**Census boundaries**: nothing to add by hand. Step 0 downloads the
TIGER/Line (2018–2020 California tracts, 2019 counties) and cartographic
(2018–2020 California tracts, 500k) files with tigris and caches them. If a
raw shapefile is already in `data/raw/census_boundaries/` under its Census
name (e.g. `tiger_line_shapefiles/2019/tl_2019_06_tract.shp`), it is used
instead.

**Baseline health outcomes** (`data/raw/baseline_health_outcomes/`)
- `BenMAP_Ready_USALEEP_AllCauseRates_2020.csv`
- `IHME_USA_COD_COUNTY_RACE_ETHN_2000_2019_MX_2019_ALL_BOTH_Y2023M06D12.CSV`
- `IHME_USA_LUNG_CANCER_COUNTY_RACE_ETHNICITY_2000_2019_MX_2019_{BOTH,FEMALE,MALE}_Y2025M06D15.csv`
- CDC WONDER IHD exports: `ihd_mortality_state_2019_CDC_{age,age_sex,age_sex_race}.csv`,
  `ihd_mortality_county_2019_CDC_{all_ages,age,age_sex}.csv`, `ihd_mortality_county_2019_CDC.csv`
- `ALRI_2019_CS3044.csv` (HCAI custom request CS3044, restricted)
- `IHME_GBD_2019_asthma.csv`
- CHIS current asthma (`chis_current_asthma_2021_2022_CKAN.csv`) and CDC
  PLACES 2021 current asthma (`places_2021_CASTHMA_CA_tract.csv`,
  `places_2021_CASTHMA_CA_county.csv`): if missing, the CHIS and PLACES
  scripts download them once (CKAN / Socrata APIs) and save them here; later
  runs read the saved copies. Keep these files to reproduce results exactly,
  since the online data can be revised. Delete them to download again.

**Population** (`data/raw/population_data/`, `data/raw/simulated_population/`)
- `ca.1990_2024.singleages.through89.90plus.txt` (SEER)
- `sfbay-tr_capacity_1_5-20230608_activitysim_data_persons.csv` (ActivitySim)

**Exposure** (`data/raw/exposure_data/port_elec/<scenario>/`)
- `<source>_concentrations.parquet`, one folder per scenario (`baseline`,
  `BF-06EP`, `BF-1EP`, `HF-1EP`)
