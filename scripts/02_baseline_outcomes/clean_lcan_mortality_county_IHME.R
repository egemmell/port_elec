# =============================================================================
# clean_lcan_mortality_county_IHME.R — IHME 2019 lung cancer mortality,
# county and state, by sex, race/ethnicity and age group
#
# Source: https://ghdx.healthdata.org/record/ihme-data/us-lung-cancer-county-race-ethnicity-2000-2019
#
# Writes: data/processed/lcan_mortality_county_2019_IHME.csv
# =============================================================================

library(tidyverse)
library(stringr)

source("config.R")

# =============================================================================
# A. Male, female and both-sexes files
# =============================================================================

lcan_files <- c(
  "data/raw/baseline_health_outcomes/IHME_USA_LUNG_CANCER_COUNTY_RACE_ETHNICITY_2000_2019_MX_2019_BOTH_Y2025M06D15.csv",
  "data/raw/baseline_health_outcomes/IHME_USA_LUNG_CANCER_COUNTY_RACE_ETHNICITY_2000_2019_MX_2019_FEMALE_Y2025M06D15.csv",
  "data/raw/baseline_health_outcomes/IHME_USA_LUNG_CANCER_COUNTY_RACE_ETHNICITY_2000_2019_MX_2019_MALE_Y2025M06D15.csv"
)

# =============================================================================
# B. Load, clean and recode
# (the original read the three files twice; the first, unused read is dropped)
# =============================================================================

lcan <- lcan_files |>
  map(\(f) {
    read_csv(f, show_col_types = FALSE) |>
      filter(str_detect(location_name, "California")) |>
      select(fips, location_name, age_name, sex_name,
             race_name, cause_name, year, metric_name, val, upper, lower)
  }) |>
  bind_rows() |>
  mutate(
    location_name = str_remove(location_name, fixed(" County (California)")),
    fips = case_when(
      location_name == "California" ~ str_pad(as.character(fips), width = 2, side = "left", pad = "0"), # pad based on geography level
      TRUE                          ~ str_pad(as.character(fips), width = 5, side = "left", pad = "0")
    ),
    geolevl = if_else(location_name == "California", "state", "county"),
    race_name = recode(race_name,
                       "AIAN"   = "American Indian / Alaskan Native",
                       "Asian"  = "Asian / Pacific Islander",
                       "Latino" = "Hispanic"
    ),
    age_name   = if_else(age_name == "All Ages", "All ages", age_name),
    cause_name = "Lung cancer mortality",
    source     = "IHME",
    mx_name    = "person-year at risk",
    q_flag     = 0L,
    year       = as.character(year),
  ) |>
  filter(
    location_name %in% c(sfba_names, "California"),
    age_name != "Age-standardized"     # exclude age-standardized estimates
  ) |>
  select(
    geoid    = fips,
    geolevl  = geolevl,
    lctn_nm  = location_name,
    age_grp  = age_name,
    sex_grp  = sex_name,
    race_grp = race_name,
    otcm_nm  = cause_name,
    year,
    source,
    mx_name,
    mx       = val,
    mx_lower = lower,
    mx_upper = upper,
    q_flag
  )

# =============================================================================
# C. QA checks
# =============================================================================

message(sprintf("Geographies retained: %d (expected 10: 9 counties + California)", n_distinct(lcan$geoid)))
message(sprintf("Sex groups: %s", paste(unique(lcan$sex_grp), collapse = ", ")))
message(sprintf("Missing rates: %d", sum(is.na(lcan$mx))))
summary(lcan$mx)

# =============================================================================
# D. Write output
# =============================================================================

write_csv(lcan, outcome_files[["lcan_ihme"]], append = FALSE)
rm(lcan, lcan_files)
gc()
