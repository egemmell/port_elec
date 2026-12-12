# =============================================================================
# R/exposure_loaders.R  (was src/analysis/exposure_loaders_port_elec_10292026.R)
# Helpers for reading the outputs of scripts/03_exposure/prepare_exposure_population.R.
# Sourced by config.R. Same logic as before; functions are called as pkg::fn()
# so the file no longer attaches arrow/dplyr/tibble when sourced.
#
#   pop  <- load_population(prep_dir, prep_ts)
#
#   # One run (e.g. baseline burden): population + basePM25, baseNO2, baseBC
#   base <- load_run("Total", "baseline", pop, prep_dir, prep_ts)
#
#   # Two runs: population + base*, scen*, delta*   (delta = test - reference)
#   cmp  <- load_comparison("Total", "baseline", "BF-1EP", pop, prep_dir, prep_ts)
#
# Every exposure file is checked against the population file: same persons
# (ind_id) and the same tract (geoid) for every person. A mismatch means files
# from different prep runs are being mixed, and the loader stops.
# Rows are returned in population-file order, so no joins are needed.
#
# Output columns: ind_id, hsld_id, geoid, age, sex, race, aermod_cell_id,
# then the concentration columns. Single-year age is kept; age groups for the
# health-rate join come from age_lookups (R/hia_common.R).
# =============================================================================

prep_file <- function(prep_dir, prep_ts, source = NULL, run = NULL) {
  stem <- if (is.null(source)) {
    paste0("prep_", prep_ts, "_population")
  } else {
    paste("prep", source, run, prep_ts, "exp", sep = "_")
  }
  file.path(prep_dir, paste0(stem, ".parquet"))
}

load_population <- function(prep_dir, prep_ts) {
  f <- prep_file(prep_dir, prep_ts)
  if (!file.exists(f)) stop("Population file not found: ", f)
  pop <- arrow::read_parquet(f)
  if (anyDuplicated(pop$ind_id)) stop(basename(f), ": duplicated ind_id.")
  pop
}

# PM25 / NO2 / BC for one run x source, aligned to the population rows
read_exposure <- function(source, run, pop, prep_dir, prep_ts) {
  f <- prep_file(prep_dir, prep_ts, source, run)
  if (!file.exists(f))
    stop(sprintf("No exposure file for source '%s' in run '%s' (%s). ", source, run, basename(f)),
         "Check the source name and run, or the manifest — gateways missing from a run ",
         "(e.g. selby in BF-06EP) have no file.")

  e     <- arrow::read_parquet(f)
  label <- paste0(source, " / ", run)

  if (anyDuplicated(e$ind_id)) stop(label, ": duplicated ind_id.")
  if (nrow(e) != nrow(pop))
    stop(label, ": ", nrow(e), " persons vs ", nrow(pop),
         " in the population file — files from different prep runs?")

  o <- match(pop$ind_id, e$ind_id)
  if (anyNA(o))
    stop(label, ": ", sum(is.na(o)), " persons in the population file are not in this file ",
         "— files from different prep runs?")
  e <- e[o, ]

  n_geo <- sum(e$geoid != pop$geoid)
  if (n_geo > 0)
    stop(label, ": geoid differs from the population file for ", n_geo,
         " persons — files from different prep runs?")

  e[c("PM25", "NO2", "BC")]
}

load_run <- function(source, run, pop, prep_dir, prep_ts) {
  e <- read_exposure(source, run, pop, prep_dir, prep_ts)
  dplyr::bind_cols(pop, tibble::tibble(basePM25 = e$PM25, baseNO2 = e$NO2, baseBC = e$BC))
}

load_comparison <- function(source, reference, test, pop, prep_dir, prep_ts) {
  if (identical(reference, test)) stop("reference and test are the same run: ", reference)

  r <- read_exposure(source, reference, pop, prep_dir, prep_ts)
  t <- read_exposure(source, test,      pop, prep_dir, prep_ts)

  out <- dplyr::bind_cols(pop, tibble::tibble(
    basePM25 = r$PM25, baseNO2 = r$NO2, baseBC = r$BC,
    scenPM25 = t$PM25, scenNO2 = t$NO2, scenBC = t$BC
  )) |>
    dplyr::mutate(deltaPM25 = scenPM25 - basePM25,
                  deltaNO2  = scenNO2  - baseNO2,
                  deltaBC   = scenBC   - baseBC)

  # Expected for sources a scenario does not change (e.g. Passenger), so a message, not a warning
  if (isTRUE(all(out$deltaPM25 == 0 & out$deltaNO2 == 0 & out$deltaBC == 0, na.rm = TRUE)))
    message(sprintf("%s: %s and %s are identical (all deltas zero).", source, reference, test))

  attr(out, "comparison") <- c(source = source, reference = reference, test = test)
  out
}
