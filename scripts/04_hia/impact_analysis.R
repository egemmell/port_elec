# =============================================================================
# Scenario Impact — change in cases between two exposure runs
#
# For each comparison (exposure source, reference run, test run) estimates the
# change in the burden attributable to that source between the two runs.
#
# Model (per population cell; x = the source's concentration, Δx = x_test − x_ref):
#
#   Log-linear concentration–response: rate(X) = r0 × exp(β × X), where X is
#   the TOTAL concentration a person breathes (background b + this source x).
#   The observed rate m is the rate at the actual total, m = r0 × exp(β(b + x)).
#   The background concentration b is not known and is not needed: changing
#   the source's contribution multiplies the rate by exp(−β × x_ref) (source
#   removed) or exp(β × Δx) (scenario change) whatever b is, so b cancels.
#   Under a log-linear curve the RR for a given increment is the same at any
#   point on the curve; the higher absolute slope at higher concentrations is
#   carried by m.
#
#     B_ref  = m × P × (1 − exp(−β × x_ref))     burden attributable to the
#                                                 source, reference run (cases
#                                                 avoided if it went to zero)
#     ΔY     = m × P × (1 − exp(−β × Δx))         change in cases, test − ref
#                                                 (standard health impact
#                                                 function, as in BenMAP)
#     B_test = B_ref + ΔY                         burden attributable to the
#                                                 source, test run
#
#   Defining B_test as B_ref + ΔY keeps the outputs consistent
#   (ΔY = B_test − B_ref). The standard ΔY treats m as the rate at x_test; the
#   exact log-linear change with m observed at x_ref, m × P × (exp(β × Δx) − 1),
#   differs from it by a relative amount of order β × Δx (≈ 0.2% for run_01 NO2).
#   (Computing B_test as m × P × (1 − exp(−β × x_test)) with the same m is NOT
#   used: it applies the observed rate in both runs, an error of order β × x_ref.)
#
#   Assumptions behind the absolute numbers: the curve is log-linear over the
#   range of concentrations involved (with a supralinear or threshold curve the
#   effect of removing x would depend on b), and the source is as harmful per µg
#   as the mixture in the studies β comes from. If β is off by a factor k for
#   this source, ΔY and B_ref are both off by about k. In pct_change_attrib β
#   nearly cancels, so the RELATIVE change in the source's attributable burden
#   is largely insensitive to it; lead with it, and report absolute cases as
#   conditional estimates.
#
#   Source-specific burdens are not exactly additive: the B_ref values of
#   several sources sum to slightly more than the burden of all of them
#   together (negligible at these βx).
#
#   For a group of cells (total, county, tract, age group ...), ratios are
#   computed from the SUMS over the group, never as an average of cell-level
#   ratios:
#     pct_change_attrib = 100 × ΣΔY / ΣB_ref      % change in the burden
#                                                 attributable to the source
#     pct_of_cases      = 100 × ΣΔY / Σ(m × P)    ΔY as a % of ALL baseline
#                                                 cases of the outcome
#
# Sign convention: ΔY < 0 means fewer cases under the test run (a benefit);
# ΔY > 0 means more cases.
#
# -----------------------------------------------------------------------------
# How the reported estimates differ
# -----------------------------------------------------------------------------
#   y_central_pt       Point estimate. ΣΔY with the central β and the central
#                      baseline rate (mx) in every cell; no Monte Carlo.
#                      Used for the Total vs sum-of-categories check, because
#                      point estimates add up across sources (medians do not).
#
#   y_central          Monte Carlo median of ΣΔY. Each draw uses one β (shared
#     (y_lower,        by all cells) and one m per baseline-rate cell, and
#      y_upper)        computes ΔY, B_ref and B_test with the SAME draws
#                      (paired), so the UI is the interval for the change
#                      itself. Usually close to y_central_pt but not equal: the
#                      median of a sum of lognormal rate draws is not the sum of
#                      the central rates, and 1 − exp(−βΔx) is non-linear in β.
#
#   pct_change_attrib  Monte Carlo median of the per-draw ratio
#     (_lower, _upper) 100 × ΣΔY_i / ΣB_ref,i. It is NOT 100 × y_central /
#                      attrib_ref (a ratio of medians). Because β enters both
#                      numerator and denominator and βx is small, β nearly
#                      cancels: per cell the ratio is (1 − exp(−βΔx)) /
#                      (1 − exp(−βx_ref)) ≈ Δx / x_ref, so for a group it is
#                      close to the rate-weighted change in the source's
#                      concentration, Σ m P Δx / Σ m P x_ref. Its UI is
#                      therefore much narrower than
#                      the UI on cases, and close to zero width for runs whose
#                      baseline rates have no CI (e.g. USALEEP). It describes
#                      how much the source's harm changes, not how certain the
#                      health impact is; report it beside the cases.
#
#   pct_of_cases       ΔY as a share of all baseline cases of the outcome (not
#                      only those attributable to the source). Already in %.
#
#   attrib_ref,        Monte Carlo medians (and UIs) of ΣB_ref and ΣB_test.
#   attrib_test        B_test = B_ref + ΔY in every draw (see Model), so
#                      attrib_test − attrib_ref ≈ y_central (medians are not
#                      exactly additive).
#
# Inputs: the outputs of prepare_exposure_population.R, read with
# R/exposure_loaders.R (one population file + one slim exposure file per
# run × source). load_comparison() checks that both runs belong to the same
# prep run and returns base*, scen* and delta* columns per person, where base*
# and scen* are the SOURCE's concentrations in the reference and test runs.
#
# Run: Rscript scripts/04_hia/impact_analysis.R
#
# Design notes (as in the baseline burden script):
#   - Population cells are TRACT × rate_geoid × age × strata, whatever the
#     geography of the baseline rate, so impacts can be mapped by tract.
#     Concentrations are averaged within each cell (everyone in a cell shares
#     one rate). Set exact_cells <- TRUE (config.R) to split cells further by grid cell;
#     everyone in a grid cell has the same exposure, so each cell then holds
#     identical concentrations and the result equals a per-person calculation
#     (slower, more cells). With FALSE the error is second order (≈ β² × the
#     within-cell variance of x) and negligible here.
#   - Monte Carlo: β ~ Normal, ONE draw per simulation shared by all cells;
#     each baseline-rate cell (rate_geoid × age × strata) gets ONE lognormal
#     draw of m per simulation, shared by all tracts using that rate.
#     β draws can be negative when the RR's lower bound is near or below 1
#     (e.g. BC); B_ref, ΔY and B_test then flip sign together, the percent
#     change is still well defined, so those draws are kept.
#   - Seeds are set per run × pollutant (run_seed()), so every comparison uses
#     the same draws for a given run × pollutant, and results don't depend on
#     which runs are active.
#   - Draws are processed in chunks of cells to bound memory.
#   - Population and the observed (current) baseline rate m are the same in
#     both runs. A 2050 comparison is therefore the effect of 2050
#     concentrations on today's population at today's underlying rates;
#     population growth, ageing and other changes in baseline rates are not
#     modeled.
#   - m is the observed rate at the TOTAL concentration when it was measured
#     (road traffic + all other sources and background, b). Because b cancels
#     in the log-linear model, only the road-traffic part matters. For
#     comparisons against the base-year run, m is the rate at the reference
#     total (up to any difference between the rate data years and the
#     base-year emissions year). When the reference is a 2050 scenario
#     (e.g. HF-1EP vs BF-1EP), m is still the base-year rate; the true rate at
#     the reference total differs by a factor of about
#     exp(β × (x_ref − x_baseyear)), ≈ 0.2% for run_01 NO2, so the error is
#     small. Non-road concentrations and underlying rates are held at current
#     values, like population.
#   - Mortality outcomes restricted to ages 15+ (outcome_min_age, config.R).
#
# Outputs (results/port_elec/impact_analysis/, tagged impact_{source}_{reference}_{test}_{timestamp}_...):
#   impact_cells_long, impact_totals, impact_totals_wide, impact_by_age,
#   impact_by_geo (tract), impact_by_rate_geo, impact_by_county,
#   impact_by_race, impact_by_sex
#   plus impact_all_comparisons_{timestamp}_totals.csv
# =============================================================================

library(dplyr)
library(tidyr)
library(purrr)
library(readr)
library(stringr)
library(tibble)

source("config.R")   # rr_table, outcome_min_age, prep_dir, prep_ts, comparison_pairs, comparison_sources,
                     # run_specs; R/: age_lookups, apply_min_age(), exposure loaders

# =============================================================================
# A. Settings and data
#
# Age lookups (age_lookups) and apply_min_age(): R/hia_common.R
# Risk ratios (rr_table) and outcome_min_age:      config.R
# Run specifications (run_specs), comparisons:     config.R
# All are shared with baseline_burden.R (previously duplicated in both scripts).
# =============================================================================

script_name   <- "impact"
run_timestamp <- format(Sys.time(), "%Y%m%d_%H%M")
output_dir    <- file.path(results_root, "impact_analysis")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# --- Monte Carlo ----------------------------------------------------------------
# Seed from run and pollutant only, never the scenario, so reference and test
# scenarios still share draws (needed for the paired changes). Same run_seed()
# as baseline_burden.R.
run_seed <- function(run_id, rr_key) {
  codes <- utf8ToInt(paste(run_id, rr_key))
  seed + sum(codes * seq_along(codes))
}

seed  <- 2024L
n_sim <- 1000L
chunk_size <- max(250L, as.integer(5e6 %/% n_sim))    # cells processed per Monte Carlo chunk (memory control)
write_cells <- TRUE     # tract-level cell file can be several million rows
# exact_cells (split cells by grid cell = per-person result) is set in config.R,
# shared with baseline_burden.R

# Pollutant (suffix of base*/scen*/delta* columns) -> RR table key
impact_exposures <- list(
  list(pollutant = "PM25", rr_key = "TotalPM25"),
  list(pollutant = "NO2",  rr_key = "NO2"),
  list(pollutant = "BC",   rr_key = "BC")
)

all_outcomes <- read_csv(all_outcomes_file) %>%
  mutate(year = as.character(year))

# Row quantiles (2.5%, 50%, 97.5%) — matrixStats is much faster if installed
row_q3 <- if (requireNamespace("matrixStats", quietly = TRUE)) {
  function(m) matrix(matrixStats::rowQuantiles(m, probs = c(0.025, 0.5, 0.975), na.rm = TRUE),
                     ncol = 3)
} else {
  message("Tip: install.packages('matrixStats') to speed up quantile calculations.")
  function(m) matrix(t(apply(m, 1, quantile, c(0.025, 0.5, 0.975),
                             na.rm = TRUE, names = FALSE)), ncol = 3)
}

# =============================================================================
# B. Core function — change in attributable cases between reference and test
# =============================================================================

run_hia_delta <- function(merged_data, all_outcomes, run_row, rr_row, pollutant,
                          comp_meta, n_sim, chunk_size = 5000L) {

  base_col  <- paste0("base",  pollutant)
  scen_col  <- paste0("scen",  pollutant)
  delta_col <- paste0("delta", pollutant)

  run_id      <- as.character(run_row$run_id)
  otcm        <- as.character(run_row$otcm_nm)
  src         <- as.character(run_row$source)
  geolvl      <- as.character(run_row$geolevl)
  age_lkp_key <- as.character(run_row$age_lookup_key)
  q_keep      <- as.integer(unlist(run_row$q_flags))
  label       <- as.character(run_row$label)
  strata      <- as.character(unlist(run_row$strata))
  strata      <- strata[!is.na(strata)]
  tag         <- sprintf("[%s | %s]", run_id, delta_col)

  # --- B1. Outcome rows ------------------------------------------------------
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

  rate_keys  <- c("rate_geoid", "age_grp", active_strata)        # baseline-rate cell
  group_cols <- c("geoid", rate_keys,                            # population cell (tract)
                  if (exact_cells) "aermod_cell_id")             # optional: uniform x per cell

  if (!"sex_grp"  %in% active_strata) outcome <- filter(outcome, sex_grp  == "Both")
  if (!"race_grp" %in% active_strata) outcome <- filter(outcome, race_grp == "Total")

  if (nrow(outcome) == 0) {
    message(tag, " No outcome rows after aggregate-row filter — skipping.")
    return(NULL)
  }

  # --- B3. Persons → population cells -----------------------------------------
  pop <- merged_data %>%
    inner_join(age_lookups[[age_lkp_key]], by = "age") %>%
    filter(!is.na(age_grp), !is.na(.data[[delta_col]]))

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
      P       = n(),
      x_base  = mean(.data[[base_col]]),    # source concentration, reference run
      x_scen  = mean(.data[[scen_col]]),    # source concentration, test run
      x_delta = mean(.data[[delta_col]]),   # Δx = x_scen − x_base, for ΔY
      .groups = "drop"
    )
  rm(pop)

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

  # Baseline-rate cell each population cell draws from (fallback cells share
  # the "Total" rate, so they share its draw)
  main_key <- do.call(paste, c(pop_cells[rate_keys], sep = "|"))
  fb_key   <- paste(do.call(paste, c(pop_cells[fb_cols], sep = "|")), "Total", sep = "|")
  pop_cells$rate_key <- ifelse(pop_cells$rate_fallback, fb_key, main_key)

  pop_cells$county <- str_sub(pop_cells$geoid, 1, 5)

  # --- B5. Monte Carlo ---------------------------------------------------------
  # β: one draw per simulation, shared by every cell.
  # m: one lognormal draw per baseline-rate cell per simulation.
  # B_ref, ΔY and B_test use the same β and m in each draw (paired).
  set.seed(run_seed(run_row$run_id, rr_row$exposure))
  n_cells    <- nrow(pop_cells)
  se_beta    <- (rr_row$beta_upper - rr_row$beta_lower) / (2 * 1.96)
  beta_draws <- rnorm(n_sim, rr_row$beta_central, se_beta)

  if (any(beta_draws <= 0)) {
    message(sprintf("%s %.1f%% of beta draws are <= 0 (RR lower bound near/below 1); kept.",
                    tag, 100 * mean(beta_draws <= 0)))
  }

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

  group_vars <- intersect(c("age_grp", "geoid", "county", "rate_geoid", "race_grp", "sex_grp"),
                          names(pop_cells))
  if (geolvl == "tract") group_vars <- setdiff(group_vars, "rate_geoid")
  group_vars <- group_vars[vapply(group_vars, function(v) n_distinct(pop_cells[[v]]) >= 2,
                                  logical(1))]

  levels_list <- set_names(lapply(group_vars, function(v) sort(unique(pop_cells[[v]]))),
                           group_vars)

  # Accumulators: rows = group levels, cols = draws
  acc_y   <- lapply(levels_list, function(l) matrix(0, length(l), n_sim, dimnames = list(l, NULL)))
  acc_tot <- acc_y                # all baseline cases, m × P
  acc_ar  <- acc_y                # attributable burden, reference (B_ref)
  acc_at  <- acc_y                # attributable burden, test (B_test)
  sum_y   <- numeric(n_sim)
  sum_tot <- numeric(n_sim)
  sum_ar  <- numeric(n_sim)
  sum_at  <- numeric(n_sim)
  cell_q  <- matrix(NA_real_, n_cells, 3)

  for (start in seq(1L, n_cells, by = chunk_size)) {
    ch    <- start:min(start + chunk_size - 1L, n_cells)
    tot_m <- pop_cells$P[ch] * rate_draws[rate_idx[ch], , drop = FALSE]    # m × P
    ar_m  <- tot_m * (1 - exp(-outer(pop_cells$x_base[ch],  beta_draws)))  # B_ref
    y_m   <- tot_m * (1 - exp(-outer(pop_cells$x_delta[ch], beta_draws)))  # ΔY (standard HIA form)
    at_m  <- ar_m + y_m                                                    # B_test

    cell_q[ch, ] <- row_q3(y_m)
    sum_y   <- sum_y   + colSums(y_m)
    sum_tot <- sum_tot + colSums(tot_m)
    sum_ar  <- sum_ar  + colSums(ar_m)
    sum_at  <- sum_at  + colSums(at_m)

    for (v in group_vars) {
      g  <- pop_cells[[v]][ch]
      ry <- rowsum(y_m,   g)
      rt <- rowsum(tot_m, g)
      ra <- rowsum(ar_m,  g)
      rb <- rowsum(at_m,  g)
      acc_y[[v]][rownames(ry), ]   <- acc_y[[v]][rownames(ry), , drop = FALSE]   + ry
      acc_tot[[v]][rownames(rt), ] <- acc_tot[[v]][rownames(rt), , drop = FALSE] + rt
      acc_ar[[v]][rownames(ra), ]  <- acc_ar[[v]][rownames(ra), , drop = FALSE]  + ra
      acc_at[[v]][rownames(rb), ]  <- acc_at[[v]][rownames(rb), , drop = FALSE]  + rb
    }
  }

  # --- B6. Outputs -----------------------------------------------------------
  meta <- bind_cols(
    comp_meta,
    tibble(
      run_id      = run_id,
      run_label   = label,
      otcm_nm     = otcm,
      source      = src,             # baseline-rate data source
      geolevl     = geolvl,          # geography of the baseline rate
      strata_used = strata_used,
      exposure    = delta_col,
      rr_key      = rr_row$exposure,
      q_flags     = paste(q_keep, collapse = ","),
      exact_cells = exact_cells,
      n_sim       = n_sim,
      analysis    = "scenario_impact"
    )
  )

  # Cell-level point estimates (central β, central rate mx) and MC UIs for ΔY.
  # y_central here is the POINT estimate per cell; summed, it gives y_central_pt.
  b0 <- rr_row$beta_central
  cells <- pop_cells %>%
    select(-rate_key) %>%
    mutate(
      y_total_central  = mx * P,                                   # all baseline cases
      attrib_ref_pt    = y_total_central * (1 - exp(-b0 * x_base)), # B_ref point estimate
      y_central        = y_total_central * (1 - exp(-b0 * x_delta)), # ΔY point estimate
      attrib_test_pt   = attrib_ref_pt + y_central,                 # B_test point estimate
      y_lower          = cell_q[, 1],
      y_upper          = cell_q[, 3]
    ) %>%
    bind_cols(meta[rep(1, n_cells), ], .)

  # Summaries from summed draw matrices (rows = groups, cols = draws).
  # Ratios are taken per draw AFTER summing over the group (ratio of sums).
  summ_mat <- function(y_m, t_m, ar_m, at_m, P_g, ypt_g, dx_g) {
    pct_m <- ifelse(t_m  >  0, 100 * y_m / t_m,  NA_real_)   # % of all baseline cases
    # % change in attributable burden. ar_m != 0 (not > 0): draws with β < 0
    # give B_ref < 0 and are still valid; dropping them would bias the UI.
    pa_m  <- ifelse(ar_m != 0, 100 * y_m / ar_m, NA_real_)
    yq  <- row_q3(y_m)
    yiq <- t(apply(y_m, 1, quantile, probs = c(0.25, 0.75), names = FALSE, na.rm = TRUE))
    pq  <- row_q3(pct_m)
    paq <- row_q3(pa_m)
    arq <- row_q3(ar_m)
    atq <- row_q3(at_m)
    tibble(
      P                       = P_g,
      delta_x_mean            = dx_g,         # population-weighted mean Δx
      y_central_pt            = ypt_g,        # ΔY point estimate (central β and rates)
      y_central               = yq[, 2],      # ΔY, Monte Carlo median
      y_lower                 = yq[, 1],
      y_upper                 = yq[, 3],
      y_p25                   = yiq[, 1],
      y_p75                   = yiq[, 2],
      rate_per_100k           = 1e5 * yq[, 2] / P_g,
      rate_per_100k_low       = 1e5 * yq[, 1] / P_g,
      rate_per_100k_high      = 1e5 * yq[, 3] / P_g,
      rate_per_100k_p25       = 1e5 * yiq[, 1] / P_g,
      rate_per_100k_p75       = 1e5 * yiq[, 2] / P_g,
      prob_increase           = rowMeans(y_m > 0),   # share of draws with more cases
      prob_decrease           = rowMeans(y_m < 0),   # share of draws with fewer cases
      pct_of_cases            = pq[, 2],      # % of all baseline cases (already in %)
      pct_of_cases_lower      = pq[, 1],
      pct_of_cases_upper      = pq[, 3],
      attrib_ref              = arq[, 2],     # burden attributable to the source, reference
      attrib_ref_lower        = arq[, 1],
      attrib_ref_upper        = arq[, 3],
      attrib_test             = atq[, 2],     # burden attributable to the source, test
      attrib_test_lower       = atq[, 1],
      attrib_test_upper       = atq[, 3],
      pct_change_attrib       = paq[, 2],     # % change in attributable burden (already in %)
      pct_change_attrib_lower = paq[, 1],
      pct_change_attrib_upper = paq[, 3]
    )
  }

  group_ui <- function(v) {
    if (!v %in% group_vars) return(NULL)
    lv    <- levels_list[[v]]
    P_g   <- as.numeric(tapply(pop_cells$P,                     pop_cells[[v]], sum)[lv])
    dx_g  <- as.numeric(tapply(pop_cells$P * pop_cells$x_delta, pop_cells[[v]], sum)[lv]) / P_g
    ypt_g <- as.numeric(tapply(cells$y_central,                 cells[[v]],     sum)[lv])
    bind_cols(
      meta[rep(1, length(lv)), ],
      tibble(!!v := lv),
      summ_mat(acc_y[[v]][lv, , drop = FALSE], acc_tot[[v]][lv, , drop = FALSE],
               acc_ar[[v]][lv, , drop = FALSE], acc_at[[v]][lv, , drop = FALSE],
               P_g, ypt_g, dx_g)
    )
  }

  total_ui <- bind_cols(
    meta,
    summ_mat(matrix(sum_y,   nrow = 1), matrix(sum_tot, nrow = 1),
             matrix(sum_ar,  nrow = 1), matrix(sum_at,  nrow = 1),
             sum(pop_cells$P), sum(cells$y_central),
             sum(pop_cells$P * pop_cells$x_delta) / sum(pop_cells$P)),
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
# C. Run every run_spec × pollutant for one comparison and write outputs
# =============================================================================

run_comparison <- function(cmp, comp_row) {

  comp_meta <- tibble(
    comparison = comp_row$label,
    exp_source = comp_row$exp_source,
    reference  = comp_row$reference,
    test       = comp_row$test
  )
  run_tag <- paste(script_name, comp_row$exp_source, comp_row$reference, comp_row$test,
                   run_timestamp, sep = "_")

  message(sprintf("\n################ %s: %s vs %s (delta = test - reference) ################",
                  comp_row$exp_source, comp_row$test, comp_row$reference))

  results <- list()

  for (i in seq_len(nrow(run_specs))) {
    run_row <- run_specs[i, ]
    message(sprintf("\n=== %s | %s: %s ===", comp_row$label, run_row$run_id, run_row$label))

    for (ex in impact_exposures) {
      rr_row <- rr_table %>% filter(otcm_nm == run_row$otcm_nm, exposure == ex$rr_key)
      if (nrow(rr_row) == 0) {
        message(sprintf("  [%s | delta%s] No RR — skipping.", run_row$run_id, ex$pollutant))
        next
      }

      res <- run_hia_delta(
        merged_data  = cmp,
        all_outcomes = all_outcomes,
        run_row      = run_row,
        rr_row       = rr_row,
        pollutant    = ex$pollutant,
        comp_meta    = comp_meta,
        n_sim        = n_sim,
        chunk_size   = chunk_size
      )
      if (!is.null(res)) results[[paste(run_row$run_id, ex$pollutant, sep = "_")]] <- res
    }
  }

  # --- Summary tables ---------------------------------------------------------
  impact_cells       <- map(results, "cells")       %>% bind_rows()
  impact_totals      <- map(results, "total_ui")    %>% bind_rows() %>%
    arrange(otcm_nm, exposure, run_id)
  impact_by_age      <- map(results, "age_ui")      %>% compact() %>% bind_rows()
  impact_by_geo      <- map(results, "geo_ui")      %>% compact() %>% bind_rows()
  impact_by_rate_geo <- map(results, "rate_geo_ui") %>% compact() %>% bind_rows()
  impact_by_county   <- map(results, "county_ui")   %>% compact() %>% bind_rows()
  impact_by_race     <- map(results, "race_ui")     %>% compact() %>% bind_rows()
  impact_by_sex      <- map(results, "sex_ui")      %>% compact() %>% bind_rows()

  # Side-by-side by pollutant — deliberately NOT summed across pollutants
  impact_wide <- impact_totals %>%
    mutate(est = sprintf("%.2f (%.2f, %.2f) | %+.1f%%", y_central, y_lower, y_upper,
                         pct_change_attrib)) %>%
    select(run_id, run_label, otcm_nm, rr_key, est) %>%
    pivot_wider(names_from = rr_key, values_from = est)

  message(sprintf(paste0("\n=== %s: change in attributable cases, %s vs %s ",
                         "(median, 95%% UI | %% change in attributable burden) ==="),
                  comp_row$exp_source, comp_row$test, comp_row$reference))
  print(impact_wide, n = Inf, width = Inf)

  # --- Write outputs ----------------------------------------------------------
  out <- function(stem) file.path(output_dir, paste0(run_tag, "_", stem, ".csv"))

  if (write_cells) write_csv(impact_cells, out("impact_cells_long"))
  write_csv(impact_totals,      out("impact_totals"))
  write_csv(impact_wide,        out("impact_totals_wide"))
  write_csv(impact_by_age,      out("impact_by_age"))
  write_csv(impact_by_geo,      out("impact_by_geo"))
  write_csv(impact_by_rate_geo, out("impact_by_rate_geo"))
  write_csv(impact_by_county,   out("impact_by_county"))
  #write_csv(impact_by_race,     out("impact_by_race"))
  #write_csv(impact_by_sex,      out("impact_by_sex"))

  message(sprintf("Outputs written with tag: %s", run_tag))

  impact_totals
}

# =============================================================================
# D. Comparisons to run (checked against the prep manifest)
# =============================================================================

manifest_path <- file.path(prep_dir, paste0("prep_", prep_ts, "_manifest.csv"))
if (!file.exists(manifest_path)) stop("Prep manifest not found: ", manifest_path)
manifest <- read_csv(manifest_path, show_col_types = FALSE)

if (is.null(comparison_sources)) comparison_sources <- unique(manifest$source)

unknown_src <- setdiff(comparison_sources, manifest$source)
if (length(unknown_src) > 0)
  stop("Sources not in the prep manifest: ", paste(unknown_src, collapse = ", "))
unknown_run <- setdiff(c(comparison_pairs$reference, comparison_pairs$test), manifest$run)
if (length(unknown_run) > 0)
  stop("Runs not in the prep manifest: ", paste(unknown_run, collapse = ", "))
if (any(comparison_pairs$reference == comparison_pairs$test))
  stop("A comparison pair has the same reference and test run.")

comparisons <- expand_grid(comparison_pairs, exp_source = comparison_sources) %>%
  mutate(label = paste(exp_source, reference, test, sep = "_"))

# A source needs an exposure file in both runs (e.g. no selby in BF_06EP)
has_file <- function(src, run) paste(run, src) %in% paste(manifest$run, manifest$source)
comparisons <- comparisons %>%
  mutate(available = map2_lgl(exp_source, reference, has_file) &
                     map2_lgl(exp_source, test,      has_file))

if (any(!comparisons$available))
  warning("Skipped — source missing from one of the runs: ",
          paste(comparisons$label[!comparisons$available], collapse = ", "),
          call. = FALSE, immediate. = TRUE)
comparisons <- filter(comparisons, available)
if (nrow(comparisons) == 0) stop("No comparisons to run.")

message("Comparisons to run (delta = test - reference):")
print(comparisons %>% select(exp_source, reference, test), n = Inf)

# =============================================================================
# E. Execute
# =============================================================================

pop <- load_population(prep_dir, prep_ts)
all_totals <- list()

for (k in seq_len(nrow(comparisons))) {
  comp_row <- comparisons[k, ]
  cmp <- load_comparison(comp_row$exp_source, comp_row$reference, comp_row$test,
                         pop, prep_dir, prep_ts)
  all_totals[[comp_row$label]] <- run_comparison(cmp, comp_row)
  rm(cmp); gc()
}

# =============================================================================
# F. Cross-comparison summary and checks
# =============================================================================

summary_all <- bind_rows(all_totals)

write_csv(summary_all,
          file.path(output_dir, paste0(script_name, "_all_comparisons_", run_timestamp, "_totals.csv")))

message("\n=== Change in attributable cases by comparison (median, 95% UI) ===")
print(
  summary_all %>%
    mutate(est = sprintf("%.2f (%.2f, %.2f)", y_central, y_lower, y_upper),
           col = paste(exp_source, test, sep = " | ")) %>%
    select(run_id, otcm_nm, rr_key, reference, col, est) %>%
    pivot_wider(names_from = col, values_from = est),
  n = Inf, width = Inf
)

# Total vs sum of the three categories (point estimates): should agree closely
# (ΔY is nearly linear in x at these concentrations); a large gap points to an
# input problem, e.g. background included in the Total exposure file.
# Percent changes are NOT additive across categories (different denominators).
cat_sources <- c("Port", "NonPort", "Passenger")
if (all(c("Total", cat_sources) %in% summary_all$exp_source)) {
  additivity <- summary_all %>%
    filter(exp_source %in% c("Total", cat_sources)) %>%
    mutate(grp = if_else(exp_source == "Total", "total", "sum_of_categories")) %>%
    group_by(reference, test, run_id, otcm_nm, rr_key, grp) %>%
    summarise(y = sum(y_central_pt), n = n(), .groups = "drop") %>%
    filter(grp == "total" | n == length(cat_sources)) %>%
    select(-n) %>%
    pivot_wider(names_from = grp, values_from = y) %>%
    filter(!is.na(total), !is.na(sum_of_categories)) %>%
    mutate(pct_diff = 100 * (total - sum_of_categories) / abs(sum_of_categories))

  message("\n=== Total vs sum of categories (point estimates) ===")
  print(additivity, n = Inf, width = Inf)
}

# Identical Total results for different test runs usually mean the same input was used twice
sigs <- summary_all %>%
  filter(exp_source == "Total") %>%
  arrange(run_id, exposure) %>%
  group_by(reference, test) %>%
  summarise(sig = paste(signif(y_central_pt, 10), collapse = "|"), .groups = "drop")
dup_sig <- sigs %>% group_by(reference, sig) %>% filter(n() > 1)
if (nrow(dup_sig) > 0)
  warning("Comparisons with identical Total results (check input files): ",
          paste(dup_sig$reference, dup_sig$test, sep = " vs ", collapse = ", "))

message(sprintf("\nComparisons completed: %s", paste(names(all_totals), collapse = ", ")))
