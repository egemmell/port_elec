# =============================================================================
# prepare_census_boundaries.R — clean and save Census TIGER/Line and
# cartographic boundary shapefiles for the analysis (run once).
#
# Inputs: Census TIGER/Line and cartographic boundary files, 2018-2020,
# downloaded with tigris (nothing to add by hand). Downloads are cached by
# tigris (tigris_use_cache), so re-runs do not download again.
#   TIGER/Line:   tl_{year}_06_tract, tl_2019_us_county       (tigris, cb = FALSE)
#   Cartographic: cb_{year}_06_tract_500k                     (tigris, cb = TRUE)
# If a raw shapefile is already in data/raw/census_boundaries/ under its
# Census name (e.g. tiger_line_shapefiles/2019/tl_2019_06_tract.shp), that
# file is read instead. tigris downloads the same Census files.
#
# Writes (data/raw/census_boundaries/{tiger_line|cartographic}_shapefiles/{year}/):
#   {tl|cb}_{year}_06_tract_cleaned.shp          all California tracts
#   {tl|cb}_{year}_06_sfbatract_cleaned.shp      SFBA tracts (config.R reads the 2019 TIGER/Line one)
#   tl_2019_06_sfbacounty_cleaned.shp            SFBA counties: COUNTYFP, NAME
#                                                (county-name lookup for the ALRI and CHIS scripts)
# =============================================================================

library(readr)
library(dplyr)
library(sf)
library(leaflet)
library(stringr)
library(ggplot2)
library(RColorBrewer)
library(tigris)

options(tigris_use_cache = TRUE)   # keep downloads between runs

options(breathe.allow_missing_tracts = TRUE)   # this script creates the tract file config.R reads
source("config.R")

# SFBA county FIPS codes (3-digit)
sfba <- sfba_fips_3

# =============================================================================
# A. Functions: get, clean and save census TIGER/Line or cartographic shapefiles
# =============================================================================

# Read a Census boundary file: the local copy if there is one, otherwise
# download it with tigris. tracts()/counties() return the same Census
# file with the same columns; counties(state = ) keeps only that state's rows
# of the national county file.
get_census_shp <- function(in_file, year, geography, file_type, state_fips) {
  if (file.exists(in_file)) {
    message("Reading local file: ", in_file)
    return(st_read(in_file))
  }
  cb <- file_type == "cartographic"
  message(sprintf("Downloading %s %s %s for state %s with tigris (no local %s)",
                  year, file_type, geography, state_fips, basename(in_file)))
  shp <- switch(geography,
                tract  = tracts(state = state_fips, cb = cb, year = year),
                county = counties(state = state_fips, cb = cb, year = year))
  st_as_sf(as.data.frame(shp))   # plain sf (drops tigris's own attributes)
}

clean_census_shp <- function(year,
                             geography  = c("tract", "county"),
                             file_type  = c("tigerline", "cartographic"),
                             state_fips = "06",
                             county_filter = NULL,
                             base_dir   = "data/raw/census_boundaries",
                             plot       = TRUE) {

  geography <- match.arg(geography)
  file_type <- match.arg(file_type)

  # --- Build input path and column selection by file type ---
  if (file_type == "tigerline") {
    in_dir   <- file.path(base_dir, "tiger_line_shapefiles", year)
    col_keep <- c("GEOID", "INTPTLAT", "INTPTLON")

    if (geography == "tract") {
      in_file <- file.path(in_dir, paste0("tl_", year, "_", state_fips, "_tract.shp"))
    } else {
      in_file <- file.path(in_dir, paste0("tl_", year, "_us_county.shp"))
    }

  } else {  # cartographic
    in_dir   <- file.path(base_dir, "cartographic_shapefiles", year)
    col_keep <- c("GEOID")  # no INTPTLAT/INTPTLON in cartographic files

    if (geography == "tract") {
      in_file <- file.path(in_dir, paste0("cb_", year, "_", state_fips, "_tract_500k.shp"))
    } else {
      in_file <- file.path(in_dir, paste0("cb_", year, "_us_county_500k.shp"))
    }
  }

  # --- Read shapefile (local copy, else tigris download) ---
  dir.create(in_dir, recursive = TRUE, showWarnings = FALSE)
  shp <- get_census_shp(in_file, year, geography, file_type, state_fips)

  # --- Filter to state (national county files only) ---
  if (geography == "county") {
    shp <- shp[shp$STATEFP == state_fips, ]
  }

  # --- Select columns (sf retains geometry automatically) ---
  available_cols <- col_keep[col_keep %in% names(shp)]
  missing_cols   <- setdiff(col_keep, names(shp))
  if (length(missing_cols) > 0) {
    warning("The following columns were not found and will be skipped: ",
            paste(missing_cols, collapse = ", "))
  }
  shp <- shp[ , available_cols]

  # --- Build output prefix by file type ---
  out_label  <- if (geography == "tract") "tract" else "county"
  out_prefix <- if (file_type == "tigerline") {
    paste0("tl_", year, "_", state_fips)
  } else {
    paste0("cb_", year, "_", state_fips)
  }

  out_state <- file.path(in_dir, paste0(out_prefix, "_", out_label, "_cleaned.shp"))

  if (plot) {
    print(ggplot(data = shp) + geom_sf() +
            ggtitle(paste(year, file_type, "-", geography, "- State level")))
  }

  st_write(shp, out_state, append = FALSE)
  message("Saved: ", out_state)

  # --- Optionally filter to county subset ---
  # County FIPS extracted from GEOID positions 3-5 for both geographies and file types:
  #   tract  GEOID = 11 chars: SS + CCC + TTTTTT
  #   county GEOID =  5 chars: SS + CCC
  if (!is.null(county_filter)) {
    shp_sub <- shp[substr(shp$GEOID, 3, 5) %in% county_filter, ]
    out_sub <- file.path(in_dir, paste0(out_prefix, "_sfba", out_label, "_cleaned.shp"))

    if (plot) {
      print(ggplot(data = shp_sub) + geom_sf() +
              ggtitle(paste(year, file_type, "-", geography, "- SFBA subset")))
    }

    st_write(shp_sub, out_sub, append = FALSE)
    message("Saved: ", out_sub)

    return(invisible(list(state = shp, county_subset = shp_sub)))
  }

  return(invisible(list(state = shp)))
}

# Usage
# clean_census_shp(year = 2020, geography = "tract",  file_type = "tigerline",    county_filter = sfba)
# clean_census_shp(year = 2019, geography = "tract",  file_type = "cartographic", county_filter = sfba)

# =============================================================================
# B. Tracts: SFBA subsets and complete state, TIGER/Line and cartographic
# =============================================================================

purrr::walk(c(2018, 2019, 2020), clean_census_shp, geography = "tract", file_type = "tigerline",    county_filter = sfba)
purrr::walk(c(2018, 2019, 2020), clean_census_shp, geography = "tract", file_type = "cartographic", county_filter = sfba)

purrr::walk(c(2018, 2019, 2020), clean_census_shp, geography = "tract", file_type = "tigerline",    county_filter = NULL)
purrr::walk(c(2018, 2019, 2020), clean_census_shp, geography = "tract", file_type = "cartographic", county_filter = NULL)

# =============================================================================
# C. SFBA county-name lookup (2019 TIGER/Line)
#
# clean_alri_county_HCAI.R and clean_asthma_prevalence_CHIS.R read this file
# with select(geoid = 1, lctn_nm = 2) and prepend "06" to the geoid, so its
# first two columns must be the 3-digit COUNTYFP and the county NAME
# (clean_census_shp() above keeps GEOID / INTPTLAT / INTPTLON instead).
# CHECK: if you still have the tl_2019_06_sfbacounty_cleaned.shp that your
# outputs were made with, compare its columns with this one.
# =============================================================================

county_in  <- "data/raw/census_boundaries/tiger_line_shapefiles/2019/tl_2019_us_county.shp"

sfba_counties <- get_census_shp(county_in, 2019, "county", "tigerline", ca_fips)
sfba_counties <- sfba_counties[sfba_counties$STATEFP == ca_fips &
                                 sfba_counties$COUNTYFP %in% sfba, c("COUNTYFP", "NAME")]
stopifnot("Expected 9 SFBA counties" = nrow(sfba_counties) == 9)

st_write(sfba_counties, sfba_county_file, append = FALSE)
message("Saved: ", sfba_county_file)

rm(sfba, clean_census_shp, get_census_shp, county_in, sfba_counties)
gc()
