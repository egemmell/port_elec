# =============================================================================
# prepare_pop_0_17_SEER.R — county population ages 0-17 by sex and
# race/ethnicity, 2019 (denominator for the HCAI ALRI rates).
#
# Source: SEER unbridged single-year-of-age population estimates (2019)
#   https://seer.cancer.gov/popdata/download.html
#
# Writes: data/raw/population_data/pop_0_17_sex_race_county_2019.csv
#   columns: fips, location_name, race_name, sex_name, year, population, age_name
#
# Sex is recoded to Male/Female BEFORE the race "Total" rows are built, so
# race Total x Male / Female are labelled (and join to the ALRI counts). The
# version first shared here recoded sex afterwards, leaving those rows as
# "1"/"2"; the original ALRI output has rates for them, so it was made with
# the order used here.
# =============================================================================

library(vroom)
library(dplyr)
library(sf)
library(readr)
library(tigris)

source("config.R")

# ── File paths ────────────────────────────────────────────────────────────────
file_path <- "data/raw/population_data/ca.1990_2024.singleages.through89.90plus.txt"

# ── Download SFBA county boundaries via tigris ────────────────────────────────
ca_counties <- counties(state = ca_fips, year = 2019, cb = FALSE) %>%
  st_as_sf() %>%
  filter(GEOID %in% sfba_fips)

fips_lookup <- ca_counties %>%
  st_drop_geometry() %>%
  transmute(fips = GEOID, location_name = NAME)

# ── Chunked parse of SEER fixed-width file ────────────────────────────────────
chunk_size <- 5000
n_chunks   <- 479
chunks     <- vector("list", n_chunks)

for (i in seq_len(n_chunks)) {
  skip <- (i - 1) * chunk_size
  message("Processing chunk ", i, "/", n_chunks, " (skipping ", skip, " rows)")

  chunk <- vroom(
    file_path,
    delim     = "\t",
    col_names = FALSE,
    skip      = skip,
    n_max     = chunk_size,
    col_types = cols(X1 = col_character())
  ) %>%
    mutate(
      year       = substr(X1, 1,  4),
      st_fips    = substr(X1, 7,  8),
      co_fips    = substr(X1, 9,  11),
      race       = substr(X1, 14, 14),
      hispanic   = substr(X1, 15, 15),
      sex_name   = substr(X1, 16, 16),
      age_name   = substr(X1, 17, 18),
      population = as.double(substr(X1, 19, 26)),
      fips       = paste0(st_fips, co_fips)
    ) %>%
    filter(
      year     == "2019",
      age_name <  18,
      fips     %in% sfba_fips
    ) %>%
    select(fips, age_name, sex_name, hispanic, race, year, population)

  if (nrow(chunk) > 0) chunks[[i]] <- chunk
}

# ── Bind and recode ───────────────────────────────────────────────────────────
pop <- bind_rows(chunks) %>%
  mutate(
    race_name = recode(race,
                       "1" = "White",
                       "2" = "Black",
                       "3" = "American Indian / Alaskan Native",
                       "4" = "Asian / Pacific Islander"
    ),
    race_name = if_else(hispanic == "1", "Hispanic", race_name)
  ) %>%
  select(-race, -hispanic)

rm(chunks); gc()

# ── Merge county names ────────────────────────────────────────────────────────
pop <- fips_lookup %>%
  left_join(pop, by = "fips")

# ── Add aggregate levels ──────────────────────────────────────────────────────
pop <- pop %>%
  mutate(sex_name = recode(sex_name, "1" = "Male", "2" = "Female"))

race_total <- pop %>%
  group_by(fips, location_name, age_name, sex_name) %>%
  summarize(population = sum(population), .groups = "drop") %>%
  mutate(race_name = "Total", year = "2019")

both_sexes <- pop %>%
  bind_rows(race_total) %>%
  group_by(fips, location_name, age_name, race_name) %>%
  summarize(population = sum(population), .groups = "drop") %>%
  mutate(sex_name = "Both", year = "2019")

pop <- bind_rows(pop, race_total, both_sexes)

# ── Collapse to ages 0-17 ─────────────────────────────────────────────────────
pop <- pop %>%
  group_by(fips, location_name, race_name, sex_name, year) %>%
  summarize(population = sum(population), .groups = "drop") %>%
  mutate(age_name = "0-17")

# ── Save ──────────────────────────────────────────────────────────────────────
write_csv(pop, pop_0_17_file, append = FALSE)

rm(both_sexes, ca_counties, fips_lookup, race_total, pop); gc()
