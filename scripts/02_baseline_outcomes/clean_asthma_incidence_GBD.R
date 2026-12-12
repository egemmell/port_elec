# =============================================================================
# clean_asthma_incidence_GBD.R — IHME GBD 2019 asthma incidence, California,
# by age group and sex
#
# State-level rates are attached to every tract in the study area in the HIA.
# Split into "Asthma incidence (children)" (<1 to 15-19) and
# "Asthma incidence (adults)" (15-19 and older); 15 to 19 is in both.
#
# Writes: data/processed/asthma_incidence_2019_IHMEGBD.csv
# =============================================================================

source("config.R")
library(dplyr)
library(stringr)
library(readr)   # added: read_csv/write_csv were used without loading readr

asth_inc <- read_csv("data/raw/baseline_health_outcomes/IHME_GBD_2019_asthma.csv")

clean_gbd <- function(raw, source = "IHMEGBD") {
  raw |>
    filter(Measure == "Incidence", Metric == "Rate") |>
    transmute(
      geoid      = ca_fips,                          # "06" from config.R
      geolevl    = "state",
      lctn_nm    = "California",
      age_grp    = case_when(
        age == "<1 year"        ~ "<1 year",
        age == "12-23 months" ~ "12 to 23 months",
        str_detect(age, "\\+")  ~ str_replace(age, "\\+ years$", " plus"),   # "95+ years" -> "95 plus"
        .default = str_replace(str_remove(age, " years$"), "-", " to ")     # "5-9 years" -> "5 to 9"
      ),
      sex_grp    = case_when(
        sex %in% c("Males", "Male")      ~ "Male",
        sex %in% c("Females", "Female")  ~ "Female",
        sex %in% c("Both", "Both sexes") ~ "Both",
        .default = sex
      ),
      race_grp   = "Total",
      otcm_nm    = "Asthma incidence",
      year       = as.numeric(year),
      source     = source,
      mx_name    = "cases/person-year",
      mx         = as.numeric(value) / 1e5,
      mx_lower   = as.numeric(lower) / 1e5,
      mx_upper   = as.numeric(upper) / 1e5,
      q_flag     = 0,
      n_imputed  = NA_real_,
      impute_src = NA_character_
    )
}

gbd_asth <- clean_gbd(asth_inc)

child_bands <- c("<1 year", "12 to 23 months", "2 to 4", "5 to 9", "10 to 14", "15 to 19")

gbd_asth_split <- bind_rows(
  gbd_asth |>
    filter(age_grp %in% child_bands) |>
    mutate(otcm_nm = "Asthma incidence (children)"),
  gbd_asth |>
    filter(!age_grp %in% child_bands | age_grp == "15 to 19") |>   # 15 to 19 in both
    mutate(otcm_nm = "Asthma incidence (adults)")
)

write_csv(gbd_asth_split, outcome_files[["asth_inc_gbd"]])

rm(asth_inc, gbd_asth, gbd_asth_split, child_bands, clean_gbd)
gc()
