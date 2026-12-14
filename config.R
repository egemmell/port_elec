# =============================================================================
# config.R — settings for the legacy (population-cell) BREATHE HIA pipeline,
# port_elec project (port electrification scenarios).
#
# Source at the top of every script: source("config.R")
# Also sources every file in R/ (functions and shared lookup tables).
#
# Research question — population health impacts of PM2.5, NO2 and BC
# attributable to passenger, port-related and non-port-related vehicle
# traffic in the San Francisco Bay Area.
#
# Nothing here attaches a package: functions are called as pkg::fn(), so
# sourcing config.R does not change which packages a script has attached.
# =============================================================================

# -----------------------------------------------------------------------------
# Study area
# -----------------------------------------------------------------------------

# San Francisco Bay Area county FIPS codes (9 counties)
sfba_fips <- c("06001", "06013", "06041", "06055", "06075",
               "06081", "06085", "06095", "06097")

# County-only FIPS (3-digit, for tract-level filtering)
sfba_fips_3 <- c("001", "013", "041", "055", "075",
                 "081", "085", "095", "097")

# County names (for datasets that use names instead of FIPS)
sfba_names <- c("Alameda", "Contra Costa", "Marin", "Napa",
                "San Francisco", "San Mateo", "Santa Clara",
                "Solano", "Sonoma")

# Named vector linking FIPS to names (useful for joins and labels)
sfba_lookup <- setNames(sfba_names, sfba_fips)

# State FIPS
ca_fips <- "06"

# Boundary vintage (2019 TIGER/Line = 2010-census tracts)
tiger_year <- 2019L

# -----------------------------------------------------------------------------
# Census tracts (written by scripts/00_geography/prepare_census_boundaries.R)
# -----------------------------------------------------------------------------
sfba_tract_file  <- "data/raw/census_boundaries/tiger_line_shapefiles/2019/tl_2019_06_sfbatract_cleaned.shp"
sfba_county_file <- "data/raw/census_boundaries/tiger_line_shapefiles/2019/tl_2019_06_sfbacounty_cleaned.shp"

if (file.exists(sfba_tract_file)) {
  sfba_tracts <- sf::st_read(sfba_tract_file, quiet = TRUE)
  ct          <- sf::st_drop_geometry(sfba_tracts)
  sfba_geoids <- ct$GEOID
} else if (!isTRUE(getOption("breathe.allow_missing_tracts"))) {
  stop("SFBA tract file not found: ", sfba_tract_file,
       "\n  Run scripts/00_geography/prepare_census_boundaries.R first.")
}

# -----------------------------------------------------------------------------
# Shared file paths (one place, so the writer and the reader always agree)
# -----------------------------------------------------------------------------
processed_dir <- "data/processed"

outcome_files <- c(
  ac_usaleep = "data/processed/ac_mortality_ct_tract_2020_USALEEP.csv",
  ac_ihme    = "data/processed/ac_mortality_county_2019_IHME.csv",
  lcan_ihme  = "data/processed/lcan_mortality_county_2019_IHME.csv",
  ihd_cdc    = "data/processed/ihd_mortality_county_state_2019_CDC_imputed_10212026.csv",
  asth_places = "data/processed/adult_currentasthma_ctract_county_2019_CDCPlaces.csv",
  asth_chis_adult = "data/processed/adult_currentasthma_state_county_2021_2022_CHIS_imputed_10222026.csv",
  asth_chis_child = "data/processed/child_currentasthma_state_county_2021_2022_CHIS_imputed_10222026.csv",
  alri_hcai  = "data/processed/alri_county_2019_HCAi.csv",
  asth_inc_gbd = "data/processed/asthma_incidence_2019_IHMEGBD.csv"
)

pop_0_17_file      <- "data/raw/population_data/pop_0_17_sex_race_county_2019.csv"
all_outcomes_file  <- "data/processed/all_baseline_outcomes_imputed_12112026.csv"

results_root <- "results/port_elec"

# -----------------------------------------------------------------------------
# Relative risks (shared by baseline_burden.R and impact_analysis.R)
# -----------------------------------------------------------------------------
rr_table <- tibble::tribble(
  ~exposure,   ~otcm_nm,                                        ~rr_central, ~rr_lower, ~rr_upper, ~increment,
  "NO2",       "All-cause mortality",                                  1.04,      1.01,      1.06,        10,
  "BC",        "All-cause mortality",                                  1.02,      1.00,      1.04,         1,
  "TotalPM25", "All-cause mortality",                                  1.03,      1.01,      1.05,         5,
  "NO2",       "Ischemic heart disease mortality",                     1.05,      1.03,      1.08,        10,
  "BC",        "Ischemic heart disease mortality",                     1.05,      0.99,      1.11,         1,
  "TotalPM25", "Ischemic heart disease mortality",                     1.07,      1.04,      1.10,         5,
  "NO2",       "Lung cancer mortality",                                1.04,      1.01,      1.07,        10,
  "BC",        "Lung cancer mortality",                                1.02,      0.88,      1.19,         1,
  "TotalPM25", "Lung cancer mortality",                                1.06,      0.99,      1.13,         5,
  #"NO2",       "Current asthma prevalence (adults)",                  1.10,      1.01,      1.21,        10, #asthma onset RR used with asthma prev data
  "NO2",       "Current asthma prevalence (children)",                 1.12,      1.02,      1.23,        10, #active asthma RR
  "BC",        "Current asthma prevalence (children)",                 1.25,      0.98,      1.59,         1, #active asthma RR
  "NO2",       "Asthma incidence (children)",                          1.05,      0.99,      1.12,        10,  # asthma onset RR
  "BC",        "Asthma incidence (children)",                          1.11,      0.94,      1.31,         1,  # asthma onset RR
  "TotalPM25", "Asthma incidence (children)",                          1.33,      0.90,      1.98,         5,  # asthma onset RR
  "NO2",       "Asthma incidence (adults)",                            1.10,      1.01,      1.21,        10,  # adult asthma onset RR
  "NO2",       "Acute lower respiratory infection (children)",         1.09,      1.03,      1.16,        10,
  "BC",        "Acute lower respiratory infection (children)",         1.30,      0.78,      2.18,         1
) |>
  dplyr::mutate(
    beta_central = log(rr_central) / increment,
    beta_lower   = log(rr_lower)   / increment,
    beta_upper   = log(rr_upper)   / increment
  )

# -----------------------------------------------------------------------------
# Minimum age for adult-derived RRs
#   The mortality RRs come from adult (18+) cohorts, so persons below min_age
#   are excluded for these outcomes. 15 is the lower edge of the first age bin
#   containing age 18 in every scheme used for them (IHME 15-19; CDC Wonder
#   and USALEEP 15-24), so no bin is split.
# -----------------------------------------------------------------------------
outcome_min_age <- c(
  "All-cause mortality"              = 15L,
  "Ischemic heart disease mortality" = 15L,
  "Lung cancer mortality"            = 15L
)

# Counterfactual concentration per pollutant for burden analyses, in the same
# units as the exposure columns (and the RR increments). 0 = burden of all
# exposure from the source.
counterfactuals <- c(TotalPM25 = 0, NO2 = 0, BC = 0)

# Population cells in baseline_burden.R and impact_analysis.R are tract x
# baseline-rate cell (age band x any sex/race strata), and the HIA uses each
# cell's MEAN concentration. TRUE also splits cells by AERMOD grid cell.
# Everyone in a grid cell has the same concentration, so every cell's
# residents then share one exposure and the result equals a per-person
# calculation (more cells, slower). The rate draws are per baseline-rate cell
# either way, so the Monte Carlo draws do not change.
# FALSE reproduces the original results; the difference is second order
# (about beta^2 x the within-cell variance of x).
exact_cells <- TRUE

# =============================================================================
# port_elec scenarios, sources and health outcome runs
# =============================================================================

# -----------------------------------------------------------------------------
# Exposure inputs (scripts/03_exposure/prepare_exposure_population.R)
# -----------------------------------------------------------------------------
exp_root     <- "data/raw/exposure_data/port_elec"
conc_pattern <- "_concentrations\\.parquet$"
runs         <- NULL         # NULL = every folder in exp_root; or c("baseline", "BF-06EP", "BF-1EP", "HF-1EP")
grid_run     <- "baseline"   # run whose grid geometry is used to locate people

# ActivitySim persons file (home_x / home_y)
population <- "data/raw/simulated_population/sfbay-tr_capacity_1_5-20230608_activitysim_data_persons.csv"

# Main road-traffic categories: file stem -> source label. Matched exactly
# (case-insensitive) on the file stem; everything else is a gateway.
category_stems <- c(PortRelated = "Port", NonPort = "NonPort", Passenger = "Passenger")
total_stem     <- "Total"   # optional modelled Total file, used only for a QA comparison

# Prep outputs
prep_dir <- "data/processed/port_elec"

# Timestamp printed at the end of prep. Both HIA scripts read this prep run.
# (baseline_burden.R also accepts NULL = newest manifest in prep_dir.)
prep_ts <-  "20261211_1346" #"20261031_0943"

# -----------------------------------------------------------------------------
# Scenario impact (scripts/04_hia/impact_analysis.R)
# -----------------------------------------------------------------------------
# Every pair is run for every exposure source. delta = test - reference.
comparison_pairs <- tibble::tribble(
  ~reference, ~test,
  "baseline", "BF-1EP",
  "BF-1EP",   "HF-1EP",
  "BF-1EP",   "BF-06EP",
  # "BF-06EP",  "BF-1EP"    # scenario vs scenario
)

# Exposure sources (as named in the prep manifest). NULL = every source.
comparison_sources <- NULL   # e.g. c("Total", "Port", "NonPort", "Passenger")

# -----------------------------------------------------------------------------
# Baseline burden (scripts/04_hia/baseline_burden.R)
# -----------------------------------------------------------------------------
# Transportation run(s) whose concentrations the burden is estimated for.
# "baseline" = burden of current concentrations. Several runs are written to
# the same output files, with a transport_run column (the plotting scripts
# expect one run per file, so run them one at a time for figures).
burden_runs <- "baseline"

# Sources to run (manifest names). NULL = every source in the run(s).
burden_sources <- NULL       # e.g. c("Total", "Port", "NonPort", "Passenger")

# Prep source names -> scenario names in the outputs. The defaults keep the
# names that results_tables.R and the plotting scripts expect (road_total,
# PortRelated, Unknown). Names not listed are kept as they are.
source_aliases <- c(Total = "road_total", Port = "PortRelated", unknown = "Unknown")

# Categories whose sum is Total, as scenario names (for the additivity check)
category_scenarios <- c("PortRelated", "NonPort", "Passenger")

# -----------------------------------------------------------------------------
# Health outcome runs (shared by both HIA scripts; same IDs and definitions)
#
# q_flags: q_flag values of the baseline-rate cells used in the run
# (pipeline-wide codes: 0 reliable, 1 suppressed/imputed, 2 unstable,
# 3 no estimate). One value: list(0L); several: list(0:2) or list(c(0L, 2L)).
# run_id also seeds the Monte Carlo draws: renaming a run changes its results.
# -----------------------------------------------------------------------------
run_specs <- tibble::tribble(
  ~run_id,   ~otcm_nm,                                       ~source,      ~geolevl, ~age_lookup_key,         ~strata,                        ~q_flags,     ~label,
  "run_01",  "All-cause mortality",                          "USALEEP",    "tract",  "USALEEP",               list(character(0)),             list(0L),     "All-cause mortality | USALEEP | tract | age",
  "run_02",  "All-cause mortality",                          "IHME",       "county", "IHME",                  list(character(0)),             list(0L),     "All-cause mortality | IHME | county | age",
  # "run_03",  "All-cause mortality",                          "IHME",       "county", "IHME",                  list("race_grp"),               list(0L),     "All-cause mortality | IHME | county | age + race",
  #"run_04",  "Current asthma prevalence (adults)",           "CDC Places", "tract",  "CDC Places",            list(character(0)),             list(0L),     "Adult asthma | CDC Places | tract | 18+",
  # "run_05",  "Current asthma prevalence (adults)",           "CDC Places", "county", "CDC Places",            list(character(0)),             list(0L),     "Adult asthma | CDC Places | county | 18+",
  # "run_06",  "Current asthma prevalence (adults)",           "CHIS",       "county", "CHIS_granular",         list(character(0)),             list(0L),     "Adult asthma | CHIS | county | granular",
  # "run_06s", "Current asthma prevalence (adults)",           "CHIS",       "county", "CHIS_granular",         list(character(0)),             list(0:1),    "Adult asthma | CHIS | county | granular | incl. imputed",
  # "run_07",  "Current asthma prevalence (adults)",           "CHIS",       "county", "CHIS_adult_aggregate",  list(character(0)),             list(0L),     "Adult asthma | CHIS | county | 18+",
  # "run_07s", "Current asthma prevalence (adults)",           "CHIS",       "county", "CHIS_adult_aggregate",  list(character(0)),             list(0:1),    "Adult asthma | CHIS | county | 18+ | incl. imputed",
  # "run_08",  "Current asthma prevalence (adults)",           "CHIS",       "state",  "CHIS_granular",         list(character(0)),             list(0L),     "Adult asthma | CHIS | state | granular",
  # "run_08s", "Current asthma prevalence (adults)",           "CHIS",       "state",  "CHIS_granular",         list(character(0)),             list(0:1),    "Adult asthma | CHIS | state | granular | incl. imputed",
  # "run_09",  "Current asthma prevalence (adults)",           "CHIS",       "state",  "CHIS_adult_aggregate",  list(character(0)),             list(0L),     "Adult asthma | CHIS | state | 18+",
  # "run_09s", "Current asthma prevalence (adults)",           "CHIS",       "state",  "CHIS_adult_aggregate",  list(character(0)),             list(0:1),    "Adult asthma | CHIS | state | 18+ | incl. imputed",
  # "run_10",  "Current asthma prevalence (children)",         "CHIS",       "county", "CHIS_granular",         list(character(0)),             list(0L),     "Child asthma | CHIS | county | granular",
  # "run_10s", "Current asthma prevalence (children)",         "CHIS",       "county", "CHIS_granular",         list(character(0)),             list(0:1),    "Child asthma | CHIS | county | granular | incl. imputed",
  #"run_11",  "Current asthma prevalence (children)",         "CHIS",       "county", "CHIS_child_aggregate",  list(character(0)),             list(0L),     "Child asthma | CHIS | county | 0-17",
  #"run_11s", "Current asthma prevalence (children)",         "CHIS",       "county", "CHIS_child_aggregate",  list(character(0)),             list(0:1),    "Child asthma | CHIS | county | 0-17 | incl. imputed",
  "run_11s2", "Current asthma prevalence (children)",         "CHIS",       "county", "CHIS_child_aggregate",  list(character(0)),             list(0:2),    "Child asthma | CHIS | county | 0-17 | incl. imputed + unstable",
  # "run_12",  "Current asthma prevalence (children)",         "CHIS",       "state",  "CHIS_granular",         list(character(0)),             list(0L),     "Child asthma | CHIS | state | granular",
  # "run_12s", "Current asthma prevalence (children)",         "CHIS",       "state",  "CHIS_granular",         list(character(0)),             list(0:1),    "Child asthma | CHIS | state | granular | incl. imputed",
  # "run_13",  "Current asthma prevalence (children)",         "CHIS",       "state",  "CHIS_child_aggregate",  list(character(0)),             list(0L),     "Child asthma | CHIS | state | 0-17",
  # "run_13s", "Current asthma prevalence (children)",         "CHIS",       "state",  "CHIS_child_aggregate",  list(character(0)),             list(0:1),    "Child asthma | CHIS | state | 0-17 | incl. imputed",
  #"run_14",  "Ischemic heart disease mortality",             "CDC Wonder", "county", "CDC Wonder",            list(character(0)),             list(0L),     "IHD | CDC Wonder | county | age",
  "run_14s", "Ischemic heart disease mortality",             "CDC Wonder", "county", "CDC Wonder",            list(character(0)),             list(0:2),    "IHD | CDC Wonder | county | age | incl. imputed + unstable",
  # "run_15",  "Ischemic heart disease mortality",             "CDC Wonder", "county", "CDC Wonder",            list("sex_grp"),                list(0L),     "IHD | CDC Wonder | county | age + sex",
  # "run_16",  "Ischemic heart disease mortality",             "CDC Wonder", "state",  "CDC Wonder",            list(character(0)),             list(0L),     "IHD | CDC Wonder | state | age",
  # "run_17",  "Ischemic heart disease mortality",             "CDC Wonder", "state",  "CDC Wonder",            list("sex_grp"),                list(0L),     "IHD | CDC Wonder | state | age + sex",
  "run_18",  "Lung cancer mortality",                        "IHME",       "county", "IHME",                  list(character(0)),             list(0L),     "Lung cancer | IHME | county | age",
  # "run_19",  "Lung cancer mortality",                        "IHME",       "county", "IHME",                  list("sex_grp"),                list(0L),     "Lung cancer | IHME | county | age + sex",
  # "run_20",  "Lung cancer mortality",                        "IHME",       "county", "IHME",                  list("race_grp"),               list(0L),     "Lung cancer | IHME | county | age + race",
  # "run_21",  "Lung cancer mortality",                        "IHME",       "county", "IHME",                  list(c("sex_grp", "race_grp")), list(0L),     "Lung cancer | IHME | county | age + sex + race",
  "run_22",  "Acute lower respiratory infection (children)", "HCAi",       "county", "HCAi",                  list(character(0)),             list(0L),     "ALRI | HCAi | county | 0-17",
  # "run_23",  "Acute lower respiratory infection (children)", "HCAi",       "county", "HCAi",                  list("sex_grp"),                list(0L),     "ALRI | HCAi | county | 0-17 + sex"
  "run_24",  "Asthma incidence (children)",                  "IHMEGBD",    "state",  "IHMEGBDc",              list(character(0)),             list(0L),     "Child asthma incidence | IHMEGBD | state | age",
  "run_25",  "Asthma incidence (adults)",                    "IHMEGBD",    "state",  "IHMEGBDa",              list(character(0)),             list(0L),     "Adult asthma incidence | IHMEGBD | state | age"
) |>
  dplyr::mutate(strata  = purrr::map(strata,  ~ .x[[1]]),
                q_flags = purrr::map(q_flags, ~ as.integer(.x[[1]])))

stopifnot("Every run needs at least one q_flag" = all(lengths(run_specs$q_flags) > 0))

# -----------------------------------------------------------------------------
# Functions and shared lookups
# -----------------------------------------------------------------------------
for (.f in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) source(.f)
rm(.f)
