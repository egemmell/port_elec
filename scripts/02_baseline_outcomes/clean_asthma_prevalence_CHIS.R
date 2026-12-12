# =============================================================================
# chis_asthma_clean.R — CHIS 2021-2022 current asthma prevalence
#
# Adult (18+) and child (0-17) current asthma prevalence by county and state.
# Suppressed cells are imputed from a donor rate, following the same q_flag
# convention and donor order as ihd_mortality_cdc.R.
#
# Source: CHIS via CKAN API (data.chhs.ca.gov)
#   Resource ID: a440b99b-ccc6-473c-bea1-2baf36b05dbe
#   Downloaded on the first run and saved as chis_raw_file
#   (data/raw/baseline_health_outcomes/); later runs read the saved copy.
# CDPH suppresses CHIS prevalence estimates when the relative standard error
# (SE / estimate) is 0.5 or more ("Prevalence not available due to unreliable
# estimate") and marks other imprecise estimates as statistically unstable.
#
# q_flag (pipeline-wide convention):
#   0 = reliable estimate, reported as-is
#   1 = suppressed cell; rate imputed from a donor (recorded in impute_src):
#         a. next geography up (state), same age group
#         b. same geography, narrowest coarser age group containing it
#       A suppressed cell with no donor becomes q_flag 3.
#   2 = statistically unstable estimate, observed rate retained — use with
#       caution
#   3 = no estimate exists at this geography under any reliability tier
#       (not published, or suppressed with no donor available)
#
# Difference from IHD: a suppressed death count is known to be 1-9, so IHD
# constrains the imputed count (truncated Poisson). A suppressed survey
# prevalence carries no bound on its value, so the donor rate is used directly.
#
# Uncertainty of imputed rates combines the donor's sampling error with the
# spread of county prevalences around the state value:
#   sd_log  = sqrt(se_log_donor^2 + tau^2)
#   CI      = mx x exp(+/- 1.96 x sd_log)      (capped at 1)
# tau is the between-county SD of log(county / state prevalence), estimated by
# method of moments from all observed county estimates (adult and child
# pooled), net of their sampling error. The CI is symmetric on the log scale,
# matching the lognormal rate draws in baseline_burden.R / impact_analysis.R.
#
# mx is a proportion (CHIS percentages / 100).
# =============================================================================

library(tidyverse)
library(httr)
library(jsonlite)
library(sf)

source("config.R")   # sfba_names

# =============================================================================
# A. Settings
# =============================================================================

resource_id <- "a440b99b-ccc6-473c-bea1-2baf36b05dbe"

# Saved copy of the CKAN download (downloaded on the first run only; delete
# it to download again). Keep it to reproduce results exactly.
chis_raw_file <- "data/raw/baseline_health_outcomes/chis_current_asthma_2021_2022_CKAN.csv"
chis_years  <- "2021-2022"

state_name  <- "California"
state_geoid <- "06"

msg_suppressed <- "Prevalence not available due to unreliable estimate"
pat_unstable   <- "statistically unstable"

tau_min_obs <- 5   # minimum observed county estimates needed to estimate tau

# Geography hierarchy (top-down), as in ihd_mortality_cdc.R
geo_order <- c("state", "county")
parent_of <- list(
  state  = NULL,
  county = list(level = "state", id = function(g) str_sub(g, 1, 2))
)

chis_outputs <- list(
  adult = list(
    otcm_suffix = " (adults)",
    age_recode  = c("18+ years" = "18 plus", "18-64 years" = "18 to 64",
                    "65+ years" = "65 plus"),
    file        = outcome_files[["asth_chis_adult"]]
  ),
  child = list(
    otcm_suffix = " (children)",
    age_recode  = c("0-4 years" = "0 to 4", "5-17 years" = "5 to 17",
                    "0-17 years" = "0 to 17"),
    file        = outcome_files[["asth_chis_child"]]
  )
)

# =============================================================================
# B. County FIPS lookup and CKAN download
# =============================================================================

fips <- st_read(sfba_county_file,
                quiet = TRUE) |>
  st_drop_geometry() |>
  select(geoid = 1, lctn_nm = 2) |>
  mutate(geoid = paste0(state_geoid, geoid))

fetch_all_ckan <- function(resource_id, query, limit = 500) {
  base_url    <- "https://data.chhs.ca.gov/api/3/action/datastore_search"
  offset      <- 0
  all_records <- list()
  repeat {
    url <- paste0(base_url, "?resource_id=", resource_id,
                  "&q=", URLencode(query), "&limit=", limit, "&offset=", offset)
    records <- GET(url) |> content(as = "parsed", type = "application/json") |>
      pluck("result", "records")
    if (length(records) == 0) break
    all_records[[length(all_records) + 1]] <- records
    offset <- offset + limit
  }
  bind_rows(all_records)
}

chis <- cached_download(chis_raw_file, function() {
  message("Downloading CHIS ", chis_years, " asthma data...")
  fetch_all_ckan(resource_id, chis_years)
})
message(sprintf("CHIS rows: %d", nrow(chis)))

# =============================================================================
# C. Helpers
# =============================================================================

dash <- function(x) str_replace_all(x, "\u2013", "-")

# Age bounds from labels such as "0 to 4", "18 plus", "All ages"
age_bounds <- function(x) {
  lo <- suppressWarnings(as.numeric(str_extract(x, "^\\d+")))
  hi <- case_when(
    str_detect(x, "^\\d+ to \\d+$") ~ suppressWarnings(as.numeric(str_extract(x, "\\d+$"))),
    str_detect(x, "^\\d+ plus$")    ~ Inf,
    TRUE                            ~ NA_real_
  )
  lo[x == "All ages"] <- 0
  hi[x == "All ages"] <- Inf
  tibble(age_lo = lo, age_hi = hi)
}

# Log-scale SE implied by a 95% CI
se_log_from_ci <- function(lower, upper) {
  if_else(!is.na(lower) & !is.na(upper) & lower > 0 & upper > 0,
          (log(upper) - log(lower)) / (2 * 1.96), NA_real_)
}

# One outcome (adult or child): clean, flag, and complete the expected grid
clean_chis <- function(data, age_recode, otcm_suffix) {

  areas <- c(sfba_names, state_name)

  d <- data |>
    mutate(YEARS = dash(as.character(YEARS)), age_raw = dash(`AGE GROUP`)) |>
    filter(YEARS == chis_years, COUNTY %in% areas, age_raw %in% names(age_recode))

  if (nrow(d) == 0) stop("No CHIS rows for ", chis_years, otcm_suffix, " — check YEARS / AGE GROUP labels.")

  dups <- count(d, COUNTY, age_raw) |> filter(n > 1)
  if (nrow(dups) > 0) stop("Duplicate CHIS rows for: ",
                           paste(dups$COUNTY, dups$age_raw, sep = " / ", collapse = "; "))

  d <- d |>
    mutate(
      ci       = dash(`95% CONFIDENCE INTERVAL`),
      mx       = suppressWarnings(as.numeric(`CURRENT PREVALENCE`)) / 100,
      mx_lower = as.numeric(str_match(ci, "([0-9.]+)\\s*-\\s*([0-9.]+)")[, 2]) / 100,
      mx_upper = as.numeric(str_match(ci, "([0-9.]+)\\s*-\\s*([0-9.]+)")[, 3]) / 100,
      comment  = str_trim(coalesce(as.character(COMMENT), "")),
      age_grp  = unname(age_recode[age_raw]),
      q_flag   = case_when(
        comment == msg_suppressed                 ~ 1L,
        str_detect(comment, pat_unstable)         ~ 2L,
        comment == "" & !is.na(mx)                ~ 0L,
        comment == "" &  is.na(mx)                ~ 3L,
        TRUE                                      ~ NA_integer_
      )
    )

  unknown <- unique(d$comment[is.na(d$q_flag)])
  if (length(unknown) > 0) {
    warning("Unrecognised CHIS comment(s), treated as unstable (2) if a value ",
            "is given, else 3: ", paste(unknown, collapse = " | "))
    d <- mutate(d, q_flag = coalesce(q_flag, if_else(is.na(mx), 3L, 2L)))
  }

  # Suppressed cells carry no value of their own
  d <- mutate(d, across(c(mx, mx_lower, mx_upper), ~ if_else(q_flag == 1L, NA_real_, .x)))

  # Every area x age group appears; unpublished cells become q_flag 3
  expand_grid(COUNTY = areas, age_grp = unname(age_recode)) |>
    left_join(select(d, COUNTY, age_grp, mx, mx_lower, mx_upper, q_flag),
              by = c("COUNTY", "age_grp")) |>
    mutate(
      q_flag   = coalesce(q_flag, 3L),
      geolevl  = if_else(COUNTY == state_name, "state", "county"),
      otcm_nm  = paste0("Current asthma prevalence", otcm_suffix),
      sex_grp  = "Both",
      race_grp = "Total",
      source   = "CHIS",
      mx_name  = "prevalence",
      year     = chis_years
    ) |>
    left_join(fips, by = c("COUNTY" = "lctn_nm")) |>
    mutate(geoid = if_else(geolevl == "state", state_geoid, geoid)) |>
    rename(lctn_nm = COUNTY)
}

# tau: between-county SD of log(county / state prevalence), net of sampling
# error, from all observed county estimates (method of moments)
estimate_tau <- function(d) {
  st <- d |>
    filter(geolevl == "state", q_flag %in% c(0L, 2L), mx > 0) |>
    select(otcm_nm, age_grp, mx_st = mx)

  obs <- d |>
    filter(geolevl == "county", q_flag %in% c(0L, 2L), mx > 0) |>
    mutate(se_log = se_log_from_ci(mx_lower, mx_upper)) |>
    filter(!is.na(se_log)) |>
    inner_join(st, by = c("otcm_nm", "age_grp")) |>
    mutate(dlog = log(mx / mx_st))

  if (nrow(obs) < tau_min_obs) {
    warning(sprintf("Only %d observed county estimates — tau not estimated; ",
                    nrow(obs)), "imputed CIs reflect donor sampling error only.")
    return(NA_real_)
  }
  tau2 <- mean(obs$dlog^2) - mean(obs$se_log^2)
  message(sprintf("tau from %d county estimates: %.3f (log scale)", nrow(obs), sqrt(max(tau2, 0))))
  sqrt(max(tau2, 0))
}

# Impute suppressed cells top-down through the geography hierarchy
impute_chis <- function(d, tau) {

  d <- d |>
    mutate(row_id = row_number(), impute_src = NA_character_, n_imputed = 0L,
           se_log = se_log_from_ci(mx_lower, mx_upper)) |>
    bind_cols(age_bounds(d$age_grp))

  for (lvl in intersect(geo_order, unique(d$geolevl))) {

    need <- filter(d, geolevl == lvl, q_flag == 1L)
    if (nrow(need) == 0) next

    par  <- parent_of[[lvl]]
    pool <- d |>
      filter(!is.na(mx)) |>
      select(otcm_nm, d_geoid = geoid, d_level = geolevl, d_age = age_grp,
             d_lo = age_lo, d_hi = age_hi, d_mx = mx, d_se = se_log, d_q = q_flag)

    best <- need |>
      mutate(p_geoid = if (!is.null(par)) par$id(geoid) else NA_character_,
             p_level = if (!is.null(par)) par$level else NA_character_) |>
      select(row_id, otcm_nm, geoid, age_grp, age_lo, age_hi, p_geoid, p_level) |>
      inner_join(pool, by = "otcm_nm", relationship = "many-to-many") |>
      mutate(option = case_when(
        d_level == p_level & d_geoid == p_geoid & d_age == age_grp            ~ 1L,  # a
        d_geoid == geoid & d_age != age_grp & d_lo <= age_lo & d_hi >= age_hi ~ 2L,  # b
        TRUE                                                                  ~ NA_integer_
      )) |>
      filter(!is.na(option)) |>
      arrange(row_id, option, d_hi - d_lo, match(d_q, c(0L, 2L, 1L))) |>
      distinct(row_id, .keep_all = TRUE) |>
      mutate(
        sd_imp     = sqrt(coalesce(d_se, 0)^2 + coalesce(tau, 0)^2),
        mx         = d_mx,
        mx_lower   = d_mx * exp(-1.96 * sd_imp),
        mx_upper   = pmin(1, d_mx * exp(1.96 * sd_imp)),
        se_log     = sd_imp,
        impute_src = paste0(d_level, " rate, ", d_age),
        n_imputed  = 1L
      ) |>
      select(row_id, mx, mx_lower, mx_upper, se_log, impute_src, n_imputed)

    d <- rows_update(d, best, by = "row_id")

    no_donor <- setdiff(need$row_id, best$row_id)
    if (length(no_donor) > 0) {
      warning(sprintf("%d suppressed %s cell(s) have no donor — set to q_flag 3.",
                      length(no_donor), lvl))
      d <- d |> mutate(q_flag     = if_else(row_id %in% no_donor, 3L, q_flag),
                       impute_src = if_else(row_id %in% no_donor, "no donor", impute_src))
    }
  }

  select(d, -row_id, -se_log, -age_lo, -age_hi)
}

# =============================================================================
# D. Clean, impute, write
# =============================================================================

chis_clean <- map(chis_outputs, ~ clean_chis(chis, .x$age_recode, .x$otcm_suffix))

tau <- estimate_tau(bind_rows(chis_clean))

chis_imp <- map(chis_clean, impute_chis, tau = tau)

iwalk(chis_imp, function(d, nm) {
  message(sprintf("\n--- %s asthma: %d rows ---", nm, nrow(d)))
  print(count(d, geolevl, q_flag))
  if (any(d$n_imputed > 0)) print(count(filter(d, n_imputed > 0), geolevl, impute_src))

  ok <- with(filter(d, !is.na(mx)), all(mx_lower <= mx + 1e-12 & mx <= mx_upper + 1e-12, na.rm = TRUE))
  if (!ok) warning(nm, ": some CIs do not contain the rate.")
  if (any(is.na(d$mx) & d$q_flag != 3L)) warning(nm, ": missing rates outside q_flag 3.")

  d |>
    select(geoid, geolevl, lctn_nm, age_grp, sex_grp, race_grp,
           otcm_nm, year, source, mx_name, mx, mx_lower, mx_upper,
           q_flag, n_imputed, impute_src) |>
    write_csv(chis_outputs[[nm]]$file)
  message("Saved ", chis_outputs[[nm]]$file)
})

rm(chis, chis_clean, chis_imp, fips)
gc()
