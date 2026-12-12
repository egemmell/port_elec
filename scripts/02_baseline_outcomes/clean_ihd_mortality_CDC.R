# =============================================================================
# ihd_mortality_cdc.R — clean 2019 CDC WONDER IHD mortality rates
#
# State and county rates by age, sex and race/ethnicity. Suppressed cells are
# imputed from the next geography up, in the closest matching demographic
# stratum.
#
# Sources:
#   State by age:           http://wonder.cdc.gov/controller/saved/D76/D474F974
#   County by age/sex/race: http://wonder.cdc.gov/controller/saved/D76/D476F903
#
# q_flag (pipeline-wide convention):
#   0 = reliable estimate, reported as-is
#   1 = suppressed cell (underlying count 1-9). Count imputed as the mean of a
#       Poisson(lambda) truncated to 1-9, lambda = donor rate x cell population.
#       Donor, in order of preference (recorded in impute_src):
#         a. next geography up, closest matching demographic stratum
#         b. same geography, coarser demographic stratum
#         c. none found: midpoint of 1-9
#   2 = low/unstable count (< 20 deaths), observed rate retained — use with
#       caution
#   3 = no estimate exists at this geography under any reliability tier
#       (no rate for this stratum or no usable population denominator)
#
# Rates and 95% CIs are computed from counts and population estimates rather than taken from WONDER's
# rate columns, so observed and imputed cells are treated alike:
#   - observed count x:  exact Poisson CI for x
#   - imputed count:     exact Poisson lower limit at the truncated
#                        distribution's 2.5th percentile, upper limit at its
#                        97.5th percentile
#   - race/ethnicity groups built from Hispanic-origin fragments sum counts
#     and bounds across fragments (slightly conservative CIs for summed counts - 
#.    like "Both" male and female)
#
# Deaths with Hispanic origin "Not Stated" are counted as non-Hispanic in
# their stated race group: they add to that group's deaths but not its
# population (they are already in the population under some origin). Their
# share of deaths is reported per file, since a large share inflates
# non-Hispanic rates and deflates Hispanic ones.
#   Suppressed "Not Stated" cells have no population of their own, so their
#   lambda is a "Not Stated" death rate per non-Hispanic person (same race)
#   at the donor geography, times the cell's non-Hispanic population. Donors
#   are "Not Stated" cells only: same race, else pooled over races.
#
# Counts are not written to the output (CDC WONDER data use terms).
# =============================================================================

library(tidyverse)

source("config.R")

# =============================================================================
# A. Settings
# =============================================================================

raw_dir  <- "data/raw/baseline_health_outcomes"
out_file <- outcome_files[["ihd_cdc"]]   # ihd_mortality_county_state_2019_CDC_imputed_10212026.csv

files <- tribble(
  ~file,                                              ~geolevl,
  "ihd_mortality_state_2019_CDC_age.csv",             "state",
  "ihd_mortality_state_2019_CDC_age_sex.csv",         "state",
  "ihd_mortality_state_2019_CDC_age_sex_race.csv",    "state",
  "ihd_mortality_county_2019_CDC_all_ages.csv",       "county",
  "ihd_mortality_county_2019_CDC_age.csv",            "county",
  "ihd_mortality_county_2019_CDC_age_sex.csv",        "county",
  "ihd_mortality_county_2019_CDC.csv",                "county"
)

otcm_nm <- "Ischemic heart disease mortality"
yr      <- "2019"

supp_lo          <- 1    # WONDER suppresses sub-national counts of 1-9
supp_hi          <- 9
unreliable_below <- 20   # WONDER flags rates on < 20 deaths as unreliable
ns_warn_share    <- 0.02 # warn if "Not Stated" deaths could exceed this share

hisp_ns <- "Not Stated"              # WONDER Hispanic Origin values
hisp_nh <- "Not Hispanic or Latino"
hisp_h  <- "Hispanic or Latino"

# Geography hierarchy, top-down. Each level names its parent and how to get
# the parent's geoid. To add national data: put "national" first and give
# state  list(level = "national", id = function(g) "US").
geo_order <- c("state", "county")
parent_of <- list(
  state  = NULL,
  county = list(level = "state", id = function(g) str_sub(g, 1, 2))
)
geoid_width <- c(state = 2, county = 5)

# WONDER column names -> standard names (first match used)
wonder_cols <- list(
  geoid    = c("County Code", "State Code"),
  lctn_nm  = c("County", "State"),
  age_grp  = c("Ten-Year Age Groups"),
  sex_grp  = c("Sex"),
  race_grp = c("Race", "Single Race 6"),
  hisp_grp = c("Hispanic Origin")
)
# Value used when a file is not stratified by a dimension. These double as
# wildcards when matching donor rates.
strata_default <- c(age_grp = "All ages", sex_grp = "Both",
                    race_grp = "Total", hisp_grp = "Total")

age_recode <- c(
  "< 1 year"    = "< 1",      "1-4 years"   = "1 to 4",
  "5-14 years"  = "5 to 14",  "15-24 years" = "15 to 24",
  "25-34 years" = "25 to 34", "35-44 years" = "35 to 44",
  "45-54 years" = "45 to 54", "55-64 years" = "55 to 64",
  "65-74 years" = "65 to 74", "75-84 years" = "75 to 84",
  "85+ years"   = "85 plus",  "All ages"    = "All ages"
)

# =============================================================================
# B. Helpers
# =============================================================================

# Exact Poisson limits for a count x
pois_lo <- function(x) if_else(x > 0, qchisq(0.025, 2 * x) / 2, 0)
pois_hi <- function(x) qchisq(0.975, 2 * (x + 1)) / 2

# Handles rows where observed population is 0 or NA
no_pop <- function(p) is.na(p) | p <= 0

# Mean and 2.5/97.5 percentiles of Poisson(lambda) truncated to [lo, hi].
# lambda NA (no donor) -> midpoint and full range.
trunc_pois <- function(lambda, lo = supp_lo, hi = supp_hi) {
  k <- lo:hi
  map_dfr(lambda, function(l) {
    if (!is.finite(l)) {
      return(tibble(t_mean = (lo + hi) / 2, t_q_lo = lo, t_q_hi = hi))
    }
    p <- dpois(k, l)
    if (sum(p) == 0) p <- as.numeric(k == if (l < lo) lo else hi)  # underflow
    p  <- p / sum(p)
    cp <- cumsum(p)
    tibble(t_mean = sum(k * p),
           t_q_lo = k[which(cp >= 0.025)[1]],
           t_q_hi = k[which(cp >= 0.975 - 1e-12)[1]])
  })
}

# Read one WONDER export into standard fragment rows
read_wonder <- function(path, geolevl) {
  df <- read_csv(path, col_types = cols(.default = col_character()),
                 show_col_types = FALSE)

  # Drop WONDER's Total rows and the notes block (no geoid)
  if ("Notes" %in% names(df)) df <- filter(df, is.na(Notes) | Notes != "Total")

  for (nm in names(wonder_cols)) {
    hit <- intersect(wonder_cols[[nm]], names(df))[1]
    if (!is.na(hit)) df <- rename(df, !!nm := all_of(hit))
  }
  df <- filter(df, !is.na(geoid))

  for (nm in names(strata_default)) {
    if (!nm %in% names(df)) df[[nm]] <- strata_default[[nm]]
  }
  if (!"lctn_nm" %in% names(df)) df$lctn_nm <- NA_character_

  df |>
    transmute(
      file     = basename(path),
      geoid    = if (geolevl %in% names(geoid_width))
                   str_pad(geoid, geoid_width[[geolevl]], "left", "0") else geoid,
      geolevl  = geolevl,
      lctn_nm  = str_remove(lctn_nm, " County, [A-Z]{2}$"),
      age_grp  = recode(age_grp, !!!age_recode),
      sex_grp, race_grp, hisp_grp,
      Population = suppressWarnings(as.numeric(Population)),
      deaths_obs = suppressWarnings(as.numeric(Deaths)),
      status = case_when(
        Deaths == "Suppressed" ~ "suppressed",
        !is.na(deaths_obs)     ~ "observed",
        TRUE                   ~ "missing"
      )
    )
}

# Report the share of deaths with Hispanic origin "Not Stated" (bounded,
# since some are suppressed). Returns the per-file summary.
report_not_stated <- function(frag) {
  frag |>
    filter(age_grp != "Not Stated", hisp_grp != "Total") |>
    mutate(ns = hisp_grp == "Not Stated") |>
    group_by(file, ns) |>
    summarise(lo = sum(deaths_obs, na.rm = TRUE) + supp_lo * sum(status == "suppressed"),
              hi = sum(deaths_obs, na.rm = TRUE) + supp_hi * sum(status == "suppressed"),
              .groups = "drop") |>
    pivot_wider(names_from = ns, values_from = c(lo, hi), values_fill = 0) |>
    transmute(file,
              ns_share_min = lo_TRUE / (lo_TRUE + hi_FALSE),
              ns_share_max = hi_TRUE / (hi_TRUE + lo_FALSE))
}

# For each row in `need`, pick the best donor rate in `donors`:
# same age group and donor_geoid; donor sex/race/hisp must equal the cell's
# or be the "all" value; prefer the most specific match, then the most
# reliable donor (q 0, then 2, then imputed 1).
find_donor <- function(need, donors) {
  need |>
    select(row_id, donor_geoid, age_grp, sex_grp, race_grp, hisp_grp) |>
    inner_join(
      donors |>
        filter(!is.na(mx), is.finite(mx), pop_lambda > 0) |>
        select(donor_geoid = geoid, age_grp, d_level = geolevl,
               d_sex = sex_grp, d_race = race_grp, d_hisp = hisp_grp,
               d_mx = mx, d_q = frag_q),
      by = c("donor_geoid", "age_grp"), relationship = "many-to-many"
    ) |>
    filter(d_sex  == sex_grp  | d_sex  == strata_default[["sex_grp"]],
           d_race == race_grp | d_race == strata_default[["race_grp"]],
           d_hisp == hisp_grp | d_hisp == strata_default[["hisp_grp"]],
           # "Not Stated" cells only take "Not Stated" donors (their rate is
           # per non-Hispanic person, not a population rate)
           hisp_grp != hisp_ns | d_hisp == hisp_ns) |>
    mutate(spec   = (d_sex == sex_grp) + (d_race == race_grp) + (d_hisp == hisp_grp),
           q_rank = match(d_q, c(0L, 2L, 1L))) |>
    arrange(row_id, desc(spec), q_rank) |>
    distinct(row_id, .keep_all = TRUE) |>
    transmute(row_id, d_mx,
              impute_src = paste0(d_level, " rate (", d_sex, " / ", d_race, " / ", d_hisp, ")"))
}

# "Not Stated" death rates pooled over races (per non-Hispanic person), as
# fallback donors for suppressed "Not Stated" cells. `deaths` is the count
# column to pool.
ns_pooled <- function(df, deaths) {
  df |>
    filter(hisp_grp == hisp_ns, !is.na({{ deaths }}), pop_lambda > 0) |>
    group_by(geoid, geolevl, age_grp, sex_grp) |>
    summarise(d = sum({{ deaths }}), pop_lambda = sum(pop_lambda), .groups = "drop") |>
    mutate(race_grp = strata_default[["race_grp"]], hisp_grp = hisp_ns,
           mx = d / pop_lambda, frag_q = 2L) |>
    select(-d)
}

# Impute suppressed fragments for one geography level
impute_level <- function(fl, parent_donors = NULL, parent_id = NULL) {
  fl <- fl |>
    mutate(mx     = if_else(status == "observed" & pop_lambda > 0,
                            deaths_obs / pop_lambda, NA_real_),
           frag_q = if_else(deaths_obs < unreliable_below, 2L, 0L))

  need <- filter(fl, status == "suppressed")
  src  <- tibble(row_id = integer(), d_mx = numeric(), impute_src = character())

  if (nrow(need) > 0 && !is.null(parent_donors)) {
    parent_donors <- bind_rows(parent_donors, ns_pooled(parent_donors, deaths_pt))
    src <- find_donor(mutate(need, donor_geoid = parent_id(geoid)), parent_donors)
  }
  rest <- filter(need, !row_id %in% src$row_id)
  if (nrow(rest) > 0) {
    # Pooled "Not Stated" rate counts suppressed cells at their minimum (1)
    same <- bind_rows(
      filter(fl, status == "observed"),
      ns_pooled(mutate(fl, d_min = case_when(status == "observed"   ~ deaths_obs,
                                             status == "suppressed" ~ supp_lo)),
                d_min)
    )
    src  <- bind_rows(src, find_donor(mutate(rest, donor_geoid = geoid), same))
  }

  fl <- fl |>
    select(-mx, -frag_q) |>
    left_join(src, by = "row_id") |>
    mutate(lambda = if_else(status == "suppressed", d_mx * pop_lambda, NA_real_))

  tp <- trunc_pois(fl$lambda)
  
  bind_cols(fl, tp) |>
    mutate(
      impute_src = case_when(
        status == "suppressed" & no_pop(pop_lambda) ~ "not imputed (no population)",  # not imputed because no population was observed for that cell
        status == "suppressed" & is.na(d_mx)        ~ "midpoint (no donor rate)",
        status == "suppressed"                      ~ impute_src,
        TRUE                                        ~ NA_character_
      ),
      deaths_pt   = case_when(status == "observed" ~ deaths_obs,
                              status == "suppressed" & !no_pop(pop_lambda) ~ t_mean),  
      deaths_q_lo = case_when(status == "observed" ~ deaths_obs,
                              status == "suppressed" & !no_pop(pop_lambda) ~ t_q_lo),  
      deaths_q_hi = case_when(status == "observed" ~ deaths_obs,
                              status == "suppressed" & !no_pop(pop_lambda) ~ t_q_hi),  
      deaths_min = case_when(status == "observed"   ~ deaths_obs,
                             status == "suppressed" ~ supp_lo),
      mx     = if_else(pop_lambda > 0, deaths_pt / pop_lambda, NA_real_),
      frag_q = case_when(status == "suppressed"                     ~ 1L,
                         status == "observed" & deaths_obs < unreliable_below ~ 2L,
                         status == "observed"                       ~ 0L,
                         TRUE                                       ~ 3L)
    ) |>
    select(-t_mean, -t_q_lo, -t_q_hi, -d_mx, -lambda)
  
}

# =============================================================================
# C. Read all files as fragments
# =============================================================================

frag_raw <- files |>
  pmap_dfr(function(file, geolevl) read_wonder(file.path(raw_dir, file), geolevl))

# "Not Stated" Hispanic origin: report share of deaths
ns_share <- report_not_stated(frag_raw)
if (nrow(ns_share) > 0) {
  message("Deaths with Hispanic origin 'Not Stated' (counted as non-Hispanic), share of deaths:")
  pwalk(ns_share, function(file, ns_share_min, ns_share_max) {
    message(sprintf("  %-50s %.2f%% to %.2f%%", file, 100 * ns_share_min, 100 * ns_share_max))
  })
  if (any(ns_share$ns_share_max > ns_warn_share)) {
    warning("'Not Stated' deaths may exceed ", 100 * ns_warn_share,
            "% of deaths in at least one file; counting them as non-Hispanic ",
            "inflates non-Hispanic rates and understates Hispanic rates.")
  }
}

# Deaths of unknown age have no denominator and are dropped.
# pop_lambda: the population a cell's rate is expressed per. For "Not Stated"
# cells this is the non-Hispanic population of the same stratum; Population
# is set to 0 so they add deaths, not people, when aggregated.
nh_pop <- frag_raw |>
  filter(hisp_grp == hisp_nh) |>
  select(geoid, geolevl, age_grp, sex_grp, race_grp, nh_pop = Population)

frag <- frag_raw |>
  filter(age_grp != "Not Stated") |>
  left_join(nh_pop, by = c("geoid", "geolevl", "age_grp", "sex_grp", "race_grp")) |>
  mutate(
    pop_lambda = if_else(hisp_grp == hisp_ns, nh_pop, Population),
    Population = if_else(hisp_grp == hisp_ns, 0, Population)
  ) |>
  select(-nh_pop) |>
  mutate(row_id = row_number())

dups <- frag |> count(geoid, geolevl, age_grp, sex_grp, race_grp, hisp_grp) |> filter(n > 1)
if (nrow(dups) > 0) stop("Duplicate strata across input files:\n",
                         paste(capture.output(print(dups)), collapse = "\n"))

unk_age <- setdiff(unique(frag$age_grp), age_recode)
if (length(unk_age) > 0) warning("Age groups not in age_recode: ", paste(unk_age, collapse = ", "))

# =============================================================================
# D. Impute suppressed fragments, top-down through the geography hierarchy
# =============================================================================

done <- list()
for (lvl in intersect(geo_order, unique(frag$geolevl))) {
  par <- parent_of[[lvl]]
  parent_donors <- if (!is.null(par) && par$level %in% names(done)) done[[par$level]] else NULL
  done[[lvl]] <- impute_level(filter(frag, geolevl == lvl),
                              parent_donors,
                              if (!is.null(par)) par$id else NULL)
}
frag_imp <- bind_rows(done)

# =============================================================================
# E. Aggregate fragments into race/ethnicity groups and compute rates
# =============================================================================

ihd <- frag_imp |>
  mutate(race_grp = case_when(
    hisp_grp == hisp_h                                         ~ "Hispanic",
    hisp_grp %in% c(hisp_nh, hisp_ns) & race_grp == "Total"    ~ "Non-Hispanic",
    TRUE                                                       ~ race_grp   # incl. Not Stated
  )) |>
  group_by(geoid, geolevl, lctn_nm, age_grp, sex_grp, race_grp) |>
  summarise(
    Population  = sum(Population),
    deaths_pt   = sum(deaths_pt),
    deaths_q_lo = sum(deaths_q_lo),
    deaths_q_hi = sum(deaths_q_hi),
    deaths_min  = sum(deaths_min),
    n_imputed   = sum(status == "suppressed"),
    n_missing   = sum(status == "missing"),
    n_nopop     = sum(status == "suppressed" & no_pop(pop_lambda)),
    impute_src  = paste(sort(unique(na.omit(impute_src))), collapse = "; "),
    .groups = "drop"
  ) |>
  mutate(
    q_flag = case_when(
      is.na(Population) | Population <= 0 | n_missing > 0 | n_nopop > 0 ~ 3L, #catches cases not imputed due to 0 population
      n_imputed > 0 & deaths_min < unreliable_below                     ~ 1L,
      deaths_pt < unreliable_below                                      ~ 2L,
      TRUE                                                              ~ 0L
    ),
    mx       = if_else(q_flag == 3L, NA_real_, deaths_pt / Population),
    mx_lower = if_else(q_flag == 3L, NA_real_, pois_lo(deaths_q_lo) / Population),
    mx_upper = if_else(q_flag == 3L, NA_real_, pois_hi(deaths_q_hi) / Population),
    impute_src = na_if(impute_src, ""),
    otcm_nm  = otcm_nm,
    year     = yr,
    source   = "CDC Wonder",
    mx_name  = "person-years at risk"
  )

# =============================================================================
# F. QA checks
# =============================================================================

message(sprintf("Fragments read:              %d", nrow(frag)))
message(sprintf("Output rows:                 %d", nrow(ihd)))
print(count(ihd, geolevl, q_flag))

message("Donor used for imputed fragments:")
print(frag_imp |> filter(status == "suppressed") |> count(geolevl, impute_src, sort = TRUE))

stopifnot(
  "Missing rates outside q_flag 3" = !any(is.na(ihd$mx) & ihd$q_flag != 3L),
  "CI does not contain rate"       = with(filter(ihd, q_flag != 3L),
                                          all(mx_lower <= mx + 1e-12 & mx <= mx_upper + 1e-12))
)

message("Rates (per 100k) by q_flag:")
print(ihd |> group_by(geolevl, q_flag) |>
        summarise(across(mx, list(min = min, median = median, max = max),
                         .names = "{.fn}"), .groups = "drop") |>
        mutate(across(c(min, median, max), ~ .x * 1e5)))

# =============================================================================
# G. Write output (no counts, per WONDER data use terms)
# =============================================================================

ihd |>
  select(geoid, geolevl, lctn_nm, age_grp, sex_grp, race_grp,
         otcm_nm, year, source, mx_name, mx, mx_lower, mx_upper,
         q_flag, n_imputed, impute_src) |>
  write_csv(out_file)

message("Saved ", out_file)
rm(frag_raw, frag, frag_imp, done)
gc()
