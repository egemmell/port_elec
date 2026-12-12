# =============================================================================
# prepare_exposure_population.R
# Merges BEAM CORE / AERMOD concentration grids with the simulated population.
# Writes ONE population file and ONE slim exposure file per run x source.
# Comparisons (delta = test - reference) are made downstream with
# exposure_loaders.R, so any two runs can be compared without re-running prep.
#
# Research question — population health impacts of PM2.5, NO2 and BC
# attributable to passenger, port-related and non-port-related vehicle
# traffic in the San Francisco Bay Area.
#
# Inputs:
#   exp_root/{run}/...*_concentrations.parquet, one file per source
#     runs: baseline, BF-06EP, BF-1EP, HF-1EP (default: every folder)
#   Each parquet: aermod_cell_id, TotalPM25, NO2, BC, geometry (WKB).
#   Files are found recursively, so a nested products/concentrations/ folder
#   is fine.
#
#   Two kinds of source:
#     category — PortRelated (-> "Port"), NonPort, Passenger. The main
#                road-traffic categories; summed to "Total".
#     gateway  — every other file (oakland_port, sfo_airport,
#                oakland_port__and__redwood_city_port, Unknown_gateway, ...).
#                Separate, smaller sources; NOT added to Total.
#   Gateway names are shortened from the file name: first word, extended with
#   further words until unique (oakland, sanfrancisco, sanjose, sfo,
#   oaklandredwood, unknown, ...). Names are built across all runs, so a
#   gateway has the same name everywhere.
#   Categories are required in every run. A gateway may be missing from a run
#   (e.g. no selby_port in BF_06EP); that run then has no file for it.
#
#   population  — ActivitySim persons file (home_x / home_y), set in config.R
#   tract_shp   — 2019 SFBA census tracts (sfba_tract_file in config.R)
#
# Settings: config.R (exposure folder, runs, grid run, population file,
# category file stems, output folder).
#
# Method:
#   1. Population is joined to tracts and to grid cells ONCE (using the grid
#      of grid_run). Every concentration file is matched by aermod_cell_id,
#      so each person has the same cell and geoid in every output file. The
#      script stops if any file lacks a cell used by the population.
#   2. Total = Port + NonPort + Passenger, cell by cell, in every run. A
#      modelled Total file, if present, is only compared to the sum (QA).
#
# Outputs (data/processed/port_elec/), all sharing one {timestamp}:
#   prep_{timestamp}_population.parquet
#     ind_id, hsld_id, geoid, age, sex, race, aermod_cell_id
#   prep_{source}_{run}_{timestamp}_exp.parquet    one per run x source
#     geoid, ind_id, PM25, NO2, BC
#     e.g. prep_richmond_baseline_..., prep_Total_BF_1EP_...
#   prep_{timestamp}_manifest.csv — one row per exposure file, with QA stats
#
#   All files are sorted by ind_id. Do not mix files from different
#   timestamps: exposure_loaders.R checks ind_id and geoid against the
#   population file and stops on any mismatch.
# =============================================================================

library(sf)
library(arrow)
library(dplyr)
library(readr)
library(stringr)
library(purrr)
library(tibble)

source("config.R")   # exp_root, conc_pattern, runs, grid_run, population,
                     # category_stems, total_stem, prep_dir

# =============================================================================
# A. Settings
# =============================================================================

script_name   <- "prep"
run_timestamp <- format(Sys.time(), "%Y%m%d_%H%M")

tract_shp  <- sfba_tract_file   # 2019 SFBA tracts (config.R)
out_dir    <- prep_dir

grid_crs <- 26910   # concentration grid (UTM 10N)
pop_crs  <- 4269    # home_x / home_y (NAD83 lon/lat)

component_sources <- unname(category_stems)   # summed to Total
pollutants        <- c("PM25", "NO2", "BC")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

if (is.null(runs)) runs <- basename(list.dirs(exp_root, recursive = FALSE))
if (length(runs) == 0) stop("No run folders found in ", exp_root)
missing_dirs <- runs[!dir.exists(file.path(exp_root, runs))]
if (length(missing_dirs) > 0)
  stop("Run folder(s) not found in ", exp_root, ": ", paste(missing_dirs, collapse = ", "))
if (!grid_run %in% runs) stop("grid_run '", grid_run, "' is not among the runs.")

message("Runs: ", paste(runs, collapse = ", "), " | grid from: ", grid_run)

# =============================================================================
# B. Find and classify concentration files in each run folder
# =============================================================================

file_stem <- function(paths) trimws(sub(conc_pattern, "", basename(paths)))

# Short, unique, lower-case names for gateway files. Combined runs
# ("a__and__b") are the concatenation of each part's short name.
gateway_names <- function(stems) {
  parts  <- strsplit(tolower(stems), "__and__", fixed = TRUE)
  places <- unique(unlist(parts))
  words  <- strsplit(places, "_", fixed = TRUE)

  prefix <- function(w, k) paste0(w[seq_len(min(k, length(w)))], collapse = "")

  short <- vapply(seq_along(places), function(i) {
    w <- words[[i]]
    for (k in seq_along(w)) {
      cand <- prefix(w, k)
      if (!cand %in% vapply(words[-i], prefix, "", k = k)) return(cand)
    }
    paste0(w, collapse = "")
  }, "")
  names(short) <- places

  vapply(parts, function(p) paste0(short[p], collapse = ""), "")
}

find_conc_files <- function(run) {
  paths <- list.files(file.path(exp_root, run), pattern = conc_pattern,
                      full.names = TRUE, recursive = TRUE)
  if (length(paths) == 0)
    stop("No files matching '", conc_pattern, "' under ", file.path(exp_root, run))

  stem  <- file_stem(paths)
  i_cat <- match(tolower(stem), tolower(names(category_stems)))
  fmap  <- tibble(
    run         = run,
    stem        = stem,
    source_type = case_when(!is.na(i_cat)                        ~ "category",
                            tolower(stem) == tolower(total_stem) ~ "total_file",
                            TRUE                                 ~ "gateway"),
    source      = unname(category_stems[i_cat]),   # gateways named below
    path        = paths
  )

  if (anyDuplicated(tolower(fmap$stem)))
    stop(run, ": the same file name appears more than once: ",
         paste(unique(fmap$stem[duplicated(tolower(fmap$stem))]), collapse = ", "))
  miss <- setdiff(component_sources, fmap$source)
  if (length(miss) > 0)
    stop(run, ": missing category file(s): ",
         paste(names(category_stems)[category_stems %in% miss], collapse = ", "))
  fmap
}

file_maps <- map(set_names(runs), find_conc_files)

# Gateway names from the union of all runs -> same name everywhere
gw_stems <- sort(unique(unlist(map(file_maps, ~ .x$stem[.x$source_type == "gateway"]))))
gw_short <- if (length(gw_stems) > 0) set_names(gateway_names(gw_stems), tolower(gw_stems)) else character()

file_maps <- map(file_maps, function(fm) {
  is_gw <- fm$source_type == "gateway"
  fm$source[is_gw] <- unname(gw_short[tolower(fm$stem[is_gw])])
  fm$source[fm$source_type == "total_file"] <- "Total"
  fm
})

all_labels <- c(component_sources, "Total", unname(gw_short))
if (anyDuplicated(tolower(all_labels)))
  stop("Source names are not unique: ",
       paste(unique(all_labels[duplicated(tolower(all_labels))]), collapse = ", "))

source_order <- c(component_sources, "Total", sort(unname(gw_short)))

message("\nSources (file stem -> source):")
print(bind_rows(file_maps) %>%
        distinct(source_type, stem, source) %>%
        arrange(match(source, source_order)), n = Inf)

# Gateways missing from some runs: no file is written for them in that run
for (r in runs) {
  miss <- setdiff(unname(gw_short), file_maps[[r]]$source)
  if (length(miss) > 0)
    warning(r, ": no file for gateway(s) ", paste(miss, collapse = ", "),
            " — no exposure file will be written for them in this run.",
            call. = FALSE, immediate. = TRUE)
}
message(sprintf("%d categories + Total + %d gateways across %d runs.",
                length(component_sources), length(gw_short), length(runs)))

# =============================================================================
# C. Population (once) — recode and locate homes
# =============================================================================

pop <- read_csv(population, show_col_types = FALSE) %>%
  select(person_id, household_id, age, sex, hispanic, race_id, home_x, home_y) %>%
  mutate(
    race = case_when(
      hispanic == 1            ~ "Hispanic",
      race_id == 1             ~ "White",
      race_id == 2             ~ "Black",
      race_id %in% c(3, 4, 5)  ~ "American Indian / Alaskan Native",
      race_id %in% c(6, 7)     ~ "Asian or Pacific Islander",
      race_id %in% c(8, 9)     ~ "Other",
      TRUE                     ~ NA_character_
    ),
    sex = recode(as.character(sex), "1" = "Male", "2" = "Female")
  ) %>%
  select(ind_id = person_id, hsld_id = household_id, age, sex, race, home_x, home_y) %>%
  st_as_sf(coords = c("home_x", "home_y"), crs = pop_crs) %>%
  st_transform(grid_crs)

n_pop <- nrow(pop)

# =============================================================================
# D. Census tracts (once)
# =============================================================================

ct <- st_read(tract_shp, quiet = TRUE) %>%
  st_transform(grid_crs) %>%
  select(geoid = GEOID)

popct <- st_join(pop, ct, join = st_intersects, left = TRUE) # keep all persons, even if no intersection with ct
no_tract <- is.na(popct$geoid) # find people not joined to a tract and snap to nearest tract within 500 m
if (any(no_tract)) {
  near <- st_nearest_feature(popct[no_tract, ], ct)
  dist <- as.numeric(st_distance(popct[no_tract, ], ct[near, ], by_element = TRUE))
  ok   <- dist <= 500                     # snap only if within 500 m
  popct$geoid[which(no_tract)[ok]] <- ct$geoid[near[ok]]
  message(sprintf("Snapped %d persons to nearest tract (max %.0f m); %d left unassigned.",
                  sum(ok), max(c(0, dist[ok])), sum(!ok)))
  popct <- popct %>% filter(!is.na(geoid))
}

n_tract_dup <- sum(duplicated(popct$ind_id))
popct <- popct %>% distinct(ind_id, .keep_all = TRUE)   # keep only one match for homes on a tract boundary
message(sprintf("Persons: %s | outside SFBA tracts (dropped): %s | on tract boundaries (deduplicated): %s",
                format(n_pop, big.mark = ","),
                format(n_pop - nrow(popct), big.mark = ","),
                format(n_tract_dup, big.mark = ",")))

rm(pop, ct); gc()

# =============================================================================
# E. Person -> grid cell (once, from grid_run's grid geometry)
# =============================================================================

read_grid <- function(path) {
  read_parquet(path, col_select = c("aermod_cell_id", "geometry")) %>%
    mutate(geometry = st_as_sfc(structure(as.list(geometry), class = "WKB"), crs = grid_crs)) %>%
    st_as_sf()
}

grid_map <- file_maps[[grid_run]]
grid     <- read_grid(grid_map$path[grid_map$source == component_sources[1]])

person_cell <- st_join(popct, grid, join = st_intersects, left = FALSE) %>%
  st_drop_geometry()

n_cell_dup  <- sum(duplicated(person_cell$ind_id))
person_cell <- person_cell %>%
  distinct(ind_id, .keep_all = TRUE) %>%   # homes on a cell edge
  arrange(ind_id)                          # every output file uses this row order
message(sprintf("Persons outside the grid (dropped): %s | on cell edges (deduplicated): %s",
                format(nrow(popct) - nrow(person_cell), big.mark = ","),
                format(n_cell_dup, big.mark = ",")))

cells_used <- unique(person_cell$aermod_cell_id)
rm(popct, grid); gc()

# =============================================================================
# F. Population file (once)
# =============================================================================

f_pop <- file.path(out_dir, paste0(script_name, "_", run_timestamp, "_population.parquet"))
write_parquet(person_cell %>% select(ind_id, hsld_id, geoid, age, sex, race, aermod_cell_id),
              f_pop)
message(sprintf("\nSaved %s (%s persons, %d tracts)", f_pop,
                format(nrow(person_cell), big.mark = ","), n_distinct(person_cell$geoid)))

# =============================================================================
# G. Cell-level concentrations per run (sources + summed Total)
# =============================================================================

read_conc <- function(path, label) {
  conc <- read_parquet(path, col_select = c("aermod_cell_id", "TotalPM25", "NO2", "BC")) %>%
    rename(PM25 = TotalPM25)
  if (anyDuplicated(conc$aermod_cell_id))
    stop(label, ": duplicated aermod_cell_id in concentration file.")
  miss <- setdiff(cells_used, conc$aermod_cell_id)
  if (length(miss) > 0)
    stop(label, ": ", length(miss), " grid cells used by the population are missing — ",
         "this file's grid differs from the grid used to locate people.")
  conc %>% filter(aermod_cell_id %in% cells_used)   # keep only cells where people live
}

# Returns long table: source, aermod_cell_id, PM25, NO2, BC
load_run_cells <- function(fmap) {
  run  <- fmap$run[1]
  srcs <- fmap %>% filter(source_type != "total_file")

  conc <- map2(srcs$path, srcs$source, ~ read_conc(.x, paste(run, .y))) %>%
    set_names(srcs$source)

  # Total = categories only. NA in any category -> NA Total (no zero-filling)
  total <- bind_rows(conc[component_sources]) %>%
    group_by(aermod_cell_id) %>%
    summarise(across(all_of(pollutants), sum), .groups = "drop")

  if (any(fmap$source_type == "total_file")) {
    tf  <- read_conc(fmap$path[fmap$source_type == "total_file"], paste(run, "Total (file)"))
    cmp <- inner_join(total, tf, by = "aermod_cell_id", suffix = c("_sum", "_file"))
    d   <- map_dbl(pollutants, ~ max(abs(cmp[[paste0(.x, "_sum")]] - cmp[[paste0(.x, "_file")]]),
                                     na.rm = TRUE))
    message(sprintf("%s: Total file vs sum of categories, max |diff| — PM2.5 %.3g, NO2 %.3g, BC %.3g (summed Total used)",
                    run, d[1], d[2], d[3]))
  }

  bind_rows(c(conc, list(Total = total)), .id = "source")
}

# =============================================================================
# H. One slim exposure file per run x source
# =============================================================================

manifest <- list()

for (r in runs) {

  message(sprintf("\n=== %s ===", r))
  run_cells <- load_run_cells(file_maps[[r]])

  for (s in intersect(source_order, unique(run_cells$source))) {

    cs  <- filter(run_cells, source == s)
    idx <- match(person_cell$aermod_cell_id, cs$aermod_cell_id)   # every cell present (read_conc)

    exp <- tibble(
      geoid  = person_cell$geoid,
      ind_id = person_cell$ind_id,
      PM25   = cs$PM25[idx],
      NO2    = cs$NO2[idx],
      BC     = cs$BC[idx]
    )

    f_out <- file.path(out_dir, paste0(paste(script_name, s, r, run_timestamp, sep = "_"),
                                       "_exp.parquet"))
    write_parquet(exp, f_out)

    q <- exp %>%
      summarise(
        run         = r,
        source      = s,
        source_type = if (s %in% gw_short) "gateway" else "category",
        file        = basename(f_out),
        n_persons   = n(),
        n_missing   = sum(!complete.cases(pick(PM25, NO2, BC))),
        across(c(PM25, NO2, BC),
               list(mean  = ~ mean(.x, na.rm = TRUE),
                    max   = ~ max(.x, na.rm = TRUE),
                    n_neg = ~ sum(.x < 0, na.rm = TRUE)))
      )
    manifest[[paste(r, s)]] <- q
    message(sprintf("%-20s missing %d | mean PM2.5 %.4g  NO2 %.4g  BC %.4g  -> %s",
                    s, q$n_missing, q$PM25_mean, q$NO2_mean, q$BC_mean, basename(f_out)))

    rm(exp); gc()
  }

  rm(run_cells); gc()
}

# =============================================================================
# I. Manifest and QA
# =============================================================================

manifest_tbl <- bind_rows(manifest) %>%
  mutate(population_file = basename(f_pop), .after = file)
write_csv(manifest_tbl, file.path(out_dir, paste0(script_name, "_", run_timestamp, "_manifest.csv")))

message("\n=== Population-mean concentrations by run x source ===")
print(manifest_tbl %>% select(run, source, n_missing, ends_with("_mean")), n = Inf, width = Inf)

message("\n=== Exposure files per source (x = written) ===")
print(manifest_tbl %>%
        mutate(written = "x") %>%
        select(source, run, written) %>%
        tidyr::pivot_wider(names_from = run, values_from = written, values_fill = "") %>%
        arrange(match(source, source_order)),
      n = Inf, width = Inf)

# Identical Total means across runs usually mean the same input was copied
# (unchanged sources such as Passenger are expected to repeat, so only Total is checked)
dup_means <- manifest_tbl %>%
  filter(source == "Total") %>%
  group_by(PM25_mean, NO2_mean, BC_mean) %>%
  filter(n() > 1)
if (nrow(dup_means) > 0)
  warning("Runs with identical Total concentrations (check inputs): ",
          paste(dup_means$run, collapse = ", "))

if (any(manifest_tbl$n_missing > 0))
  warning("Some persons have missing concentrations — see n_missing in the manifest.")

message(sprintf("\nDone. Prep timestamp for exposure_loaders.R: %s", run_timestamp))
