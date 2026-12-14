# =============================================================================
# Baseline Attributable Burden — companion to impact_analysis.R
#
# Estimates the number of cases attributable to BASELINE pollutant
# concentrations (or number of cases avoided if BASELINE TrAP-related pollutants went to 0, but 
# background concentrations remained):
#
#     x_excess = max(x_base - x_cf, 0)            (computed per person)
#.    x_excess average = the average person-level concentration in a population cell 
#     y_attr   = m × P × (1 - exp(-β × x_excess))
#     PAF      = y_attr / (m × P)
#
# Pipeline: reads the outputs of prepare_exposure_population.R for one prep
# timestamp — one population file plus one exposure file per transportation
# run × source, listed in the prep manifest — and runs every source of the
# selected transportation run(s) (default: baseline) as its own scenario.
# Total (= Port + NonPort + Passenger, summed cell by cell in prep) is one of
# those sources, so no combined scenario is built here.
#
# Design notes:
#   - Population cells are always TRACT × age × strata, whatever the
#     geography of the baseline rate. County- and state-level rates are
#     attached to every tract in that county/state (rate_geoid), so burden
#     can be mapped by tract for every run. Concentrations are averaged
#     within each cell. Set exact_cells <- TRUE (config.R, shared with
#     impact_analysis.R) to split cells further by grid cell: everyone in a
#     grid cell has the same exposure, so the result then equals a per-person
#     calculation. With TRUE the outputs gain an exact_cells column (and
#     aermod_cell_id in the cell file); with FALSE they are as before.
#   - Monte Carlo: β ~ Normal (shared across all cells); each baseline-rate
#     cell (rate_geoid × age × strata) gets ONE lognormal draw per
#     simulation, shared by all tracts using that rate. Drawing per tract
#     would make county totals' uncertainty intervals too narrow.
#   - Random seeds are set per run × pollutant from the run ID and pollutant
#     (run_seed()), never from the scenario. Every scenario therefore reuses
#     the same draws for a given run × pollutant, and a run's results do not
#     depend on which other runs are active or the order they run in.
#   - Draws are processed in chunks of cells, so memory stays bounded even
#     with hundreds of thousands of tract-level cells.
#   - Run IDs and definitions are shared with impact_analysis.R (run_specs,
#     config.R).
#   - Results for different pollutants are NOT additive (BC is a component of
#     PM2.5; NO2 is correlated with both). Report them side by side.
#   - All-cause, IHD and lung cancer mortality are restricted to ages 15+
#     (outcome_min_age in config.R) because their RRs come from adult cohorts.
#   - Same limitations as the main script apply (asthma onset RRs applied to
#     prevalence; no PM2.5 RR for asthma/ALRI; no BC RR for adult asthma).
#
# Run: Rscript scripts/04_hia/baseline_burden.R
#
# Outputs (results/port_elec/burden_analysis/, tagged baseline_burden_{scenario}_{timestamp}_...):
#   burden_cells_long    — tract × age × strata cells (optional, can be large)
#   burden_totals        — study-area totals per run × pollutant
#   burden_by_geo        — by TRACT (geoid), all runs
#   burden_by_rate_geo   — by baseline-rate geography (county/state runs)
#   burden_by_county     — by county, for every run (exact county UIs, also
#                          for tract-rate runs such as run_01 / run_04)
#   burden_by_age / _race / _sex
#   (tag: baseline_burden_{scenario}_{transport run}_{timestamp})
#   plus baseline_burden_all_scenarios_{timestamp}_burden_totals.csv
#   Every summary has an n_sim column (number of Monte Carlo draws).
# =============================================================================

library(dplyr)
library(tidyr)
library(purrr)
library(readr)
library(stringr)
library(tibble)

source("config.R")   # rr_table, outcome_min_age, counterfactuals, prep_dir, prep_ts, burden_runs,
                     # burden_sources, source_aliases, category_scenarios, run_specs;
                     # R/: age_lookups, apply_min_age()

# =============================================================================
# A. Settings and data
#
# Age lookups (age_lookups) and apply_min_age():   R/hia_common.R
# Risk ratios (rr_table), outcome_min_age and
#   counterfactuals:                               config.R
# Run specifications (run_specs), transport runs,
#   sources and scenario names:                    config.R
# All are shared with impact_analysis.R (previously duplicated in both scripts).
# =============================================================================

script_name   <- "baseline_burden"
run_timestamp <- format(Sys.time(), "%Y%m%d_%H%M")
output_dir    <- file.path(results_root, "burden_analysis")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# --- Exposure files (from prepare_exposure_population.R) -----------------------
# Prep writes, for one {timestamp}:
#   prep_{timestamp}_population.parquet               ind_id, geoid, age, sex, race, ...
#   prep_{source}_{run}_{timestamp}_exp.parquet       geoid, ind_id, PM25, NO2, BC
#   prep_{timestamp}_manifest.csv                     one row per exposure file
# Files are found through the manifest, not by parsing file names, so run
# names with "_" or "-" (BF_1EP, HF-1EP) are no problem.
# prep_ts is set in config.R (NULL = newest manifest in prep_dir).
conc_dir <- prep_dir

# --- Monte Carlo ----------------------------------------------------------------
# Draws for each run × pollutant come from their own seed, run_seed(), built
# from `seed`, the run ID and the pollutant. Results are reproducible whatever
# other runs are active, and all scenarios share draws (paired comparisons).
# Use the same run_seed() in impact_analysis.R so its draws match.
seed  <- 2024L
n_sim <- 1000L     # 1,000 left visible Monte Carlo noise in BC medians; 5,000 cuts it ~2.2-fold

run_seed <- function(run_id, rr_key) {
  codes <- utf8ToInt(paste(run_id, rr_key))
  seed + sum(codes * seq_along(codes))
}

# Cells per Monte Carlo chunk. Each chunk holds a few chunk_size × n_sim
# matrices, so the chunk shrinks as n_sim grows (about 5 million values each,
# ~40 MB per matrix).
chunk_size  <- max(250L, as.integer(5e6 %/% n_sim))
write_cells <- TRUE     # tract-level cell file can be several million rows

burden_exposures <- list(
  list(col = "basePM25", rr_key = "TotalPM25"),
  list(col = "baseNO2",  rr_key = "NO2"),
  list(col = "baseBC",   rr_key = "BC")
)

all_outcomes <- read_csv(all_outcomes_file) %>%
  mutate(year = as.character(year))

# Row quantiles — matrixStats is much faster if installed
if (requireNamespace("matrixStats", quietly = TRUE)) {
  row_q <- function(m, probs) matrix(matrixStats::rowQuantiles(m, probs = probs, na.rm = TRUE),
                                     ncol = length(probs))
} else {
  message("Tip: install.packages('matrixStats') to speed up quantile calculations.")
  row_q <- function(m, probs) matrix(t(apply(m, 1, quantile, probs, na.rm = TRUE, names = FALSE)),
                                     ncol = length(probs))
}
row_q3 <- function(m) row_q(m, c(0.025, 0.5, 0.975))   # 2.5%, 50%, 97.5%

# =============================================================================
# B. Core function — baseline attributable burden (tract-level cells)
# =============================================================================

run_hia_burden <- function(merged_data, all_outcomes, run_row, rr_row,
                           exposure_col, cf, n_sim, chunk_size = 5000L) {

  run_id      <- as.character(run_row$run_id)
  otcm        <- as.character(run_row$otcm_nm)
  src         <- as.character(run_row$source)
  geolvl      <- as.character(run_row$geolevl)
  age_lkp_key <- as.character(run_row$age_lookup_key)
  q_keep      <- as.integer(unlist(run_row$q_flags))
  label       <- as.character(run_row$label)
  strata      <- as.character(unlist(run_row$strata))
  strata      <- strata[!is.na(strata)]
  tag         <- sprintf("[%s | %s]", run_id, exposure_col)

  # --- B1. Outcome rows ------------------------------------------------------
  # %in%, not <=: q_keep can hold several values, e.g. 0:2 or c(0, 2)
  outcome <- all_outcomes %>%
    filter(otcm_nm == otcm, source == src, geolevl == geolvl,
           q_flag %in% q_keep, age_grp != "All ages")

  if (nrow(outcome) == 0) {
    message(tag, " No outcome data — skipping.")
    return(NULL)
  }

  # --- B2. Active strata + aggregate-row filter ------------------------------
  active_strata <- strata[vapply(strata, function(s)
    s %in% names(outcome) && n_distinct(outcome[[s]]) > 1, logical(1))]

  strata_used <- paste(c("Age", c(sex_grp = "Sex", race_grp = "Race")[active_strata]),
                       collapse = " + ")

  rate_keys  <- c("rate_geoid", "age_grp", active_strata)   # baseline-rate cell
  group_cols <- c("geoid", rate_keys,                       # population cell (tract)
                  if (exact_cells) "aermod_cell_id")        # optional: uniform x per cell

  if (!"sex_grp"  %in% active_strata) outcome <- filter(outcome, sex_grp  == "Both")
  if (!"race_grp" %in% active_strata) outcome <- filter(outcome, race_grp == "Total")

  if (nrow(outcome) == 0) {
    message(tag, " No outcome rows after aggregate-row filter — skipping.")
    return(NULL)
  }

  # --- B3. Persons → tract-level population cells ---------------------------
  pop <- merged_data %>%
    inner_join(age_lookups[[age_lkp_key]], by = "age") %>%
    filter(!is.na(age_grp), !is.na(.data[[exposure_col]])) %>%
    mutate(x_excess = pmax(.data[[exposure_col]] - cf, 0))

  pop <- apply_min_age(pop, otcm, age_lookups[[age_lkp_key]], tag)

  # geoid stays the tract; rate_geoid is the geography of the baseline rate
  n_chars <- switch(geolvl, county = 5L, state = 2L, NA_integer_)
  pop <- mutate(pop, rate_geoid = if (is.na(n_chars)) geoid else str_sub(geoid, 1, n_chars))

  if ("sex_grp"  %in% active_strata && !"sex_grp"  %in% names(pop)) pop <- rename(pop, sex_grp  = sex)
  if ("race_grp" %in% active_strata && !"race_grp" %in% names(pop)) pop <- rename(pop, race_grp = race)

  if (nrow(pop) == 0) {
    message(tag, " No persons matched age lookup — skipping.")
    return(NULL)
  }

  pop_cells <- pop %>%
    group_by(across(all_of(group_cols))) %>%
    summarise(
      P        = n(),
      x_mean   = mean(.data[[exposure_col]]),
      x_excess = mean(x_excess),
      .groups  = "drop"
    )

  # --- B4. Join baseline rates on rate_geoid --------------------------------
  rate_cols    <- c("mx", "mx_lower", "mx_upper", "q_flag", "outcome_year")
  outcome_slim <- outcome %>%
    rename(rate_geoid = geoid, outcome_year = year) %>%
    select(all_of(c(rate_keys, rate_cols)))

  n_dup <- outcome_slim %>% dplyr::count(across(all_of(rate_keys))) %>% filter(n > 1) %>% nrow()
  if (n_dup > 0) warning(sprintf("%s %d duplicated rate keys — join will fan out.", tag, n_dup))

  pop_cells <- left_join(pop_cells, outcome_slim, by = rate_keys) %>%
    mutate(rate_fallback = FALSE)

  # --- B4b. Race fallback: unmatched race → "Total" rate --------------------
  fb_cols <- setdiff(rate_keys, "race_grp")

  if ("race_grp" %in% active_strata && anyNA(pop_cells$mx)) {
    unmatched <- is.na(pop_cells$mx)
    message(sprintf("%s %s persons in unmatched race — assigning 'Total' rate.",
                    tag, format(sum(pop_cells$P[unmatched]), big.mark = ",")))

    fallback <- outcome %>%
      filter(race_grp == "Total") %>%
      rename(rate_geoid = geoid, outcome_year = year) %>%
      select(all_of(c(fb_cols, rate_cols)))

    n_dup_fb <- fallback %>% dplyr::count(across(all_of(fb_cols))) %>% filter(n > 1) %>% nrow()
    if (n_dup_fb > 0) warning(sprintf("%s %d duplicated fallback keys.", tag, n_dup_fb))

    filled <- pop_cells[unmatched, ] %>%
      select(-all_of(rate_cols)) %>%
      left_join(fallback, by = fb_cols) %>%
      mutate(rate_fallback = TRUE)

    pop_cells <- bind_rows(pop_cells[!unmatched, ], filled)
  }

  # --- B4c. Drop cells with no baseline rate --------------------------------
  P_before  <- sum(pop_cells$P)
  pop_cells <- filter(pop_cells, !is.na(mx))
  P_excl    <- P_before - sum(pop_cells$P)

  if (P_excl > 0) {
    message(sprintf("%s %s persons (%.1f%%) dropped — no matching baseline rate.",
                    tag, format(P_excl, big.mark = ","), 100 * P_excl / P_before))
  }
  if (nrow(pop_cells) == 0) return(NULL)

  # Identify the baseline-rate cell each population cell draws from.
  # Fallback cells share the "Total" rate, so they share its draw.
  main_key <- do.call(paste, c(pop_cells[rate_keys], sep = "|"))
  fb_key   <- paste(do.call(paste, c(pop_cells[fb_cols], sep = "|")), "Total", sep = "|")
  pop_cells$rate_key <- ifelse(pop_cells$rate_fallback, fb_key, main_key)

  # County of each tract — county totals are reported for every run
  pop_cells$county <- str_sub(pop_cells$geoid, 1, 5)

  # --- B5. Monte Carlo: shared draws per baseline-rate cell -----------------
  n_cells    <- nrow(pop_cells)
  se_beta    <- (rr_row$beta_upper - rr_row$beta_lower) / (2 * 1.96)
  beta_draws <- rnorm(n_sim, rr_row$beta_central, se_beta)

  rate_idx <- match(pop_cells$rate_key, unique(pop_cells$rate_key))
  rates    <- pop_cells[!duplicated(pop_cells$rate_key), ]   # same order as unique()
  n_rates  <- nrow(rates)

  has_ci <- with(rates, !is.na(mx_lower) & !is.na(mx_upper) &
                   mx > 0 & mx_lower > 0 & mx_upper > 0)
  if (any(!has_ci)) {
    message(sprintf("%s %d of %d baseline-rate cells have no CI — RR uncertainty only.",
                    tag, sum(!has_ci), n_rates))
  }

  log_mean <- ifelse(rates$mx > 0, log(rates$mx), 0)
  log_sd   <- ifelse(has_ci, (log(rates$mx_upper) - log(rates$mx_lower)) / (2 * 1.96), 0)

  rate_draws <- matrix(rlnorm(n_rates * n_sim, meanlog = log_mean, sdlog = log_sd),
                       nrow = n_rates, ncol = n_sim)
  rate_draws[rates$mx == 0, ] <- 0

  # Grouping variables summarised across draws
  group_vars <- intersect(c("age_grp", "geoid", "county", "rate_geoid", "race_grp", "sex_grp"),
                          names(pop_cells))
  if (geolvl == "tract") group_vars <- setdiff(group_vars, "rate_geoid")
  group_vars <- group_vars[vapply(group_vars, function(v) n_distinct(pop_cells[[v]]) >= 2,
                                  logical(1))]

  levels_list <- set_names(lapply(group_vars, function(v) sort(unique(pop_cells[[v]]))),
                           group_vars)
  acc_y   <- lapply(levels_list, function(l) matrix(0, length(l), n_sim, dimnames = list(l, NULL)))
  acc_tot <- acc_y
  sum_y   <- numeric(n_sim)
  sum_tot <- numeric(n_sim)
  cell_q  <- matrix(NA_real_, n_cells, 3)

  # Process cells in chunks: draw matrices never exceed chunk_size × n_sim
  for (start in seq(1L, n_cells, by = chunk_size)) {
    ch    <- start:min(start + chunk_size - 1L, n_cells)
    tot_m <- pop_cells$P[ch] * rate_draws[rate_idx[ch], , drop = FALSE]   # all cases
    y_m   <- tot_m * (1 - exp(-outer(pop_cells$x_excess[ch], beta_draws))) # attributable

    cell_q[ch, ] <- row_q3(y_m)
    sum_y   <- sum_y   + colSums(y_m)
    sum_tot <- sum_tot + colSums(tot_m)

    for (v in group_vars) {
      g  <- pop_cells[[v]][ch]
      ry <- rowsum(y_m,   g)
      rt <- rowsum(tot_m, g)
      acc_y[[v]][rownames(ry), ]   <- acc_y[[v]][rownames(ry), , drop = FALSE]   + ry
      acc_tot[[v]][rownames(rt), ] <- acc_tot[[v]][rownames(rt), , drop = FALSE] + rt
    }
  }

  # --- B6. Outputs -----------------------------------------------------------
  meta <- tibble(
    run_id         = run_id,
    run_label      = label,
    otcm_nm        = otcm,
    source         = src,
    geolevl        = geolvl,          # geography of the baseline rate
    strata_used    = strata_used,
    exposure       = exposure_col,
    rr_key         = rr_row$exposure,
    counterfactual = cf,
    q_flags        = paste(q_keep, collapse = ","),
    n_sim          = n_sim,           # Monte Carlo draws behind every interval
    analysis       = "baseline_burden"
  )
  # Recorded only when TRUE, so the default outputs keep their original columns
  if (exact_cells) meta$exact_cells <- TRUE

  cells <- pop_cells %>%
    select(-rate_key) %>%
    mutate(
      af_central      = 1 - exp(-rr_row$beta_central * x_excess),
      y_total_central = mx * P,
      y_central       = y_total_central * af_central,
      y_lower         = cell_q[, 1],
      y_upper         = cell_q[, 3]
    ) %>%
    bind_cols(meta[rep(1, n_cells), ], .)

  # Summaries from summed draw matrices (rows = groups, cols = draws)
  summ_mat <- function(y_m, t_m, P_g, ypt_g) {
    paf_m <- ifelse(t_m > 0, 100 * y_m / t_m, NA_real_)
    yq  <- row_q3(y_m)
    yiq <- row_q(y_m, c(0.25, 0.75))   # interquartile range, for the box plots
    pq  <- row_q3(paf_m)
    tibble(
      P                  = P_g,
      y_central_pt       = ypt_g,
      y_central          = yq[, 2],
      y_lower            = yq[, 1],
      y_upper            = yq[, 3],
      y_p25              = yiq[, 1],
      y_p75              = yiq[, 2],
      rate_per_100k      = 1e5 * yq[, 2] / P_g,
      rate_per_100k_low  = 1e5 * yq[, 1] / P_g,
      rate_per_100k_high = 1e5 * yq[, 3] / P_g,
      rate_per_100k_p25  = 1e5 * yiq[, 1] / P_g,
      rate_per_100k_p75  = 1e5 * yiq[, 2] / P_g,
      prob_positive      = rowMeans(y_m > 0),   # share of draws with a positive effect
      paf_pct            = pq[, 2],
      paf_pct_lower      = pq[, 1],
      paf_pct_upper      = pq[, 3]
    )
  }

  group_ui <- function(v) {
    if (!v %in% group_vars) return(NULL)
    lv    <- levels_list[[v]]
    P_g   <- as.numeric(tapply(pop_cells$P,     pop_cells[[v]], sum)[lv])
    ypt_g <- as.numeric(tapply(cells$y_central, cells[[v]],     sum)[lv])
    bind_cols(
      meta[rep(1, length(lv)), ],
      tibble(!!v := lv),
      summ_mat(acc_y[[v]][lv, , drop = FALSE], acc_tot[[v]][lv, , drop = FALSE], P_g, ypt_g)
    )
  }

  total_ui <- bind_cols(
    meta,
    summ_mat(matrix(sum_y, nrow = 1), matrix(sum_tot, nrow = 1),
             sum(pop_cells$P), sum(cells$y_central)),
    pct_pop_excluded = 100 * P_excl / P_before
  )

  list(
    cells       = cells,
    total_ui    = total_ui,
    age_ui      = group_ui("age_grp"),
    geo_ui      = group_ui("geoid"),        # tract
    county_ui   = group_ui("county"),       # county (all runs)
    rate_geo_ui = group_ui("rate_geoid"),   # county / state (non-tract runs)
    race_ui     = group_ui("race_grp"),
    sex_ui      = group_ui("sex_grp")
  )
}

# =============================================================================
# C. Pipeline functions
# =============================================================================

# --- Prep files ---------------------------------------------------------------

find_manifest <- function() {
  if (is.null(prep_ts)) {
    m <- list.files(conc_dir, pattern = "^prep_\\d{8}_\\d{4}_manifest\\.csv$", full.names = TRUE)
    if (length(m) == 0) stop("No prep manifest in ", conc_dir)
    m <- sort(m) |> tail(1)
    prep_ts <<- sub("^prep_(\\d{8}_\\d{4})_manifest\\.csv$", "\\1", basename(m))
  }
  f <- file.path(conc_dir, paste0("prep_", prep_ts, "_manifest.csv"))
  if (!file.exists(f)) stop("Prep manifest not found: ", f)
  message("Prep timestamp: ", prep_ts)
  read_csv(f, show_col_types = FALSE)
}

load_prep_population <- function(manifest) {
  f <- file.path(conc_dir, unique(manifest$population_file))
  if (length(f) != 1) stop("The manifest lists more than one population file.")
  if (!file.exists(f)) stop("Population file not found: ", f)
  pop <- arrow::read_parquet(f, col_select = c("ind_id", "geoid", "age", "sex", "race",
                                               if (exact_cells) "aermod_cell_id"))
  if (!is.character(pop$geoid))   # numeric geoids lose California's leading 0
    pop$geoid <- str_pad(format(pop$geoid, scientific = FALSE, trim = TRUE), 11, pad = "0")
  if (anyDuplicated(pop$ind_id)) stop("Duplicated ind_id values in ", basename(f))
  pop
}

# Population + one exposure file -> the person-level table run_hia_burden()
# expects (age, geoid, sex, race, basePM25, baseNO2, baseBC)
load_prep_exposure <- function(file, pop) {
  f <- file.path(conc_dir, file)
  if (!file.exists(f)) stop("Exposure file not found: ", f)
  e <- arrow::read_parquet(f, col_select = c("ind_id", "geoid", "PM25", "NO2", "BC"))
  # Prep writes every file in the population file's row order (sorted by ind_id)
  if (nrow(e) != nrow(pop) || !identical(e$ind_id, pop$ind_id))
    stop(file, ": persons do not match the population file (different prep run?).")
  if (!identical(as.character(e$geoid), as.character(pop$geoid)) &&
      !all(str_pad(as.character(e$geoid), 11, pad = "0") == pop$geoid))
    stop(file, ": tract IDs do not match the population file.")
  mutate(pop, basePM25 = e$PM25, baseNO2 = e$NO2, baseBC = e$BC)
}

# Runs every run_spec × pollutant for one scenario, writes its outputs, and
# returns the study-area totals (with a scenario column) for the summary.
run_burden_scenario <- function(merged, scenario, transport_run) {

  run_tag <- paste(script_name, scenario, transport_run, run_timestamp, sep = "_")
  message(sprintf("\n################ Scenario: %s | transportation run: %s ################",
                  scenario, transport_run))

  burden_results <- list()

  for (i in seq_len(nrow(run_specs))) {
    run_row <- run_specs[i, ]
    message(sprintf("\n=== %s | %s: %s ===", scenario, run_row$run_id, run_row$label))

    for (ex in burden_exposures) {
      rr_row <- rr_table %>%
        filter(otcm_nm == run_row$otcm_nm, exposure == ex$rr_key)

      if (nrow(rr_row) == 0) {
        message(sprintf("  [%s | %s] No RR — skipping.", run_row$run_id, ex$col))
        next
      }

      # Seed from run and pollutant only: same draws in every scenario, and
      # independent of which other runs are active
      set.seed(run_seed(run_row$run_id, ex$rr_key))

      res <- run_hia_burden(
        merged_data  = merged,
        all_outcomes = all_outcomes,
        run_row      = run_row,
        rr_row       = rr_row,
        exposure_col = ex$col,
        cf           = counterfactuals[[ex$rr_key]],
        n_sim        = n_sim,
        chunk_size   = chunk_size
      )

      if (!is.null(res)) burden_results[[paste(run_row$run_id, ex$col, sep = "_")]] <- res
    }
  }

  # --- Summary tables ---------------------------------------------------------
  burden_cells       <- map(burden_results, "cells")       %>% bind_rows()
  burden_totals      <- map(burden_results, "total_ui")    %>% bind_rows() %>%
    arrange(otcm_nm, exposure, run_id)
  burden_by_age      <- map(burden_results, "age_ui")      %>% compact() %>% bind_rows()
  burden_by_geo      <- map(burden_results, "geo_ui")      %>% compact() %>% bind_rows()
  burden_by_rate_geo <- map(burden_results, "rate_geo_ui") %>% compact() %>% bind_rows()
  burden_by_county   <- map(burden_results, "county_ui")   %>% compact() %>% bind_rows()
  burden_by_race     <- map(burden_results, "race_ui")     %>% compact() %>% bind_rows()
  burden_by_sex      <- map(burden_results, "sex_ui")      %>% compact() %>% bind_rows()

  # Side-by-side by pollutant — deliberately NOT summed across pollutants
  burden_wide <- burden_totals %>%
    mutate(est = sprintf("%.1f (%.1f, %.1f)", y_central, y_lower, y_upper)) %>%
    select(run_id, run_label, otcm_nm, rr_key, est) %>%
    pivot_wider(names_from = rr_key, values_from = est)

  message(sprintf("\n=== %s: attributable cases (median, 95%% UI) ===", scenario))
  print(burden_wide, n = Inf, width = Inf)

  # --- Write outputs ----------------------------------------------------------
  out <- function(stem) file.path(output_dir, paste0(run_tag, "_", stem, ".csv"))

  if (write_cells) write_csv(burden_cells, out("burden_cells_long"))
  write_csv(burden_totals,      out("burden_totals"))
  write_csv(burden_wide,        out("burden_totals_wide"))
  write_csv(burden_by_age,      out("burden_by_age"))
  write_csv(burden_by_geo,      out("burden_by_geo"))
  write_csv(burden_by_rate_geo, out("burden_by_rate_geo"))
  write_csv(burden_by_county,   out("burden_by_county"))
  write_csv(burden_by_race,     out("burden_by_race"))
  write_csv(burden_by_sex,      out("burden_by_sex"))

  message(sprintf("Outputs written with tag: %s", run_tag))

  burden_totals %>% mutate(scenario = scenario, transport_run = transport_run, .before = 1)
}

# =============================================================================
# D. Exposure files to run (from the prep manifest)
# =============================================================================

manifest <- find_manifest()

unknown_runs <- setdiff(burden_runs, manifest$run)
if (length(unknown_runs) > 0)
  stop("Transportation run(s) not in the prep manifest: ", paste(unknown_runs, collapse = ", "),
       "\n  Runs available: ", paste(unique(manifest$run), collapse = ", "))

todo <- manifest %>%
  filter(run %in% burden_runs) %>%
  filter(if (is.null(burden_sources)) TRUE else source %in% burden_sources) %>%
  mutate(scenario = if_else(source %in% names(source_aliases),
                            unname(source_aliases[source]), source)) %>%
  select(transport_run = run, source, scenario, file)

if (!is.null(burden_sources)) {
  miss <- setdiff(burden_sources, todo$source)
  if (length(miss) > 0) warning("Sources not in the manifest for these runs: ", paste(miss, collapse = ", "))
}
if (nrow(todo) == 0) stop("No exposure files to run.")
if (anyDuplicated(paste(todo$transport_run, todo$scenario)))
  stop("Two sources map to the same scenario name — check source_aliases.")

message("Exposure files to run:")
print(todo, n = Inf)

# =============================================================================
# E. Execute
# =============================================================================

pop <- load_prep_population(manifest)
message(sprintf("Population: %s persons", format(nrow(pop), big.mark = ",")))

all_totals <- list()

for (k in seq_len(nrow(todo))) {
  merged <- load_prep_exposure(todo$file[k], pop)
  all_totals[[paste(todo$transport_run[k], todo$scenario[k])]] <-
    run_burden_scenario(merged, todo$scenario[k], todo$transport_run[k])
  rm(merged); gc()
}

# =============================================================================
# F. Cross-scenario summary and checks
# =============================================================================

summary_all <- bind_rows(all_totals)

write_csv(summary_all,
          file.path(output_dir, paste0(script_name, "_all_scenarios_", run_timestamp,
                                       "_burden_totals.csv")))

message("\n=== Attributable cases by scenario (median, 95% UI) ===")
print(
  summary_all %>%
    mutate(est = sprintf("%.1f (%.1f, %.1f)", y_central, y_lower, y_upper)) %>%
    select(transport_run, run_id, otcm_nm, rr_key, scenario, est) %>%
    pivot_wider(names_from = scenario, values_from = est),
  n = Inf, width = Inf
)

# Identical results across scenarios usually mean the same input was used twice
sigs <- summary_all %>%
  arrange(run_id, exposure) %>%
  group_by(transport_run, scenario) %>%
  summarise(sig = paste(signif(y_central_pt, 10), collapse = "|"), .groups = "drop")
dup_sig <- sigs %>% group_by(sig) %>% filter(n() > 1)
if (nrow(dup_sig) > 0) {
  warning("Scenarios with identical results (check input files): ",
          paste(dup_sig$transport_run, dup_sig$scenario, collapse = ", "))
}

# Total vs sum of the categories: Total should be slightly LOWER (attributable
# fractions are not exactly additive); a large gap points to an input problem.
total_scen <- unname(if ("Total" %in% names(source_aliases)) source_aliases["Total"] else "Total")
if (all(c(total_scen, category_scenarios) %in% summary_all$scenario)) {
  additivity <- summary_all %>%
    filter(scenario %in% c(category_scenarios, total_scen)) %>%
    mutate(grp = if_else(scenario == total_scen, "total", "sum_of_categories")) %>%
    group_by(transport_run, run_id, otcm_nm, rr_key, grp) %>%
    summarise(y = sum(y_central_pt), .groups = "drop") %>%
    pivot_wider(names_from = grp, values_from = y) %>%
    mutate(pct_diff = 100 * (total - sum_of_categories) / sum_of_categories)

  message("\n=== Total vs sum of categories (point estimates) ===")
  print(additivity, n = Inf, width = Inf)
}

message(sprintf("\nScenarios completed: %s", paste(names(all_totals), collapse = ", ")))
