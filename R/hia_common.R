# =============================================================================
# R/hia_common.R — shared by scripts/04_hia/baseline_burden.R and
# scripts/04_hia/impact_analysis.R (sourced by config.R).
#
# Moved here unchanged from the two HIA scripts, where they were duplicated:
#   age_lookups, apply_min_age(). Functions are called as pkg::fn() so this
#   file attaches nothing.
# =============================================================================

# -----------------------------------------------------------------------------
# Age bands of each baseline-rate source
# -----------------------------------------------------------------------------

age_lookups <- list(
  "USALEEP" = tibble::tibble(age = 0:99) |> dplyr::mutate(age_grp = dplyr::case_when(
    age == 0 ~ "<1 year", age <= 4 ~ "1 to 4", age <= 14 ~ "5 to 14",
    age <= 24 ~ "15 to 24", age <= 34 ~ "25 to 34", age <= 44 ~ "35 to 44",
    age <= 54 ~ "45 to 54", age <= 64 ~ "55 to 64", age <= 74 ~ "65 to 74",
    age <= 84 ~ "75 to 84", TRUE ~ "85 to 99")),

  "IHME" = tibble::tibble(age = 0:99) |> dplyr::mutate(age_grp = dplyr::case_when(
    age == 0 ~ "<1 year", age <= 4 ~ "1 to 4", age <= 9 ~ "5 to 9",
    age <= 14 ~ "10 to 14", age <= 19 ~ "15 to 19", age <= 24 ~ "20 to 24",
    age <= 29 ~ "25 to 29", age <= 34 ~ "30 to 34", age <= 39 ~ "35 to 39",
    age <= 44 ~ "40 to 44", age <= 49 ~ "45 to 49", age <= 54 ~ "50 to 54",
    age <= 59 ~ "55 to 59", age <= 64 ~ "60 to 64", age <= 69 ~ "65 to 69",
    age <= 74 ~ "70 to 74", age <= 79 ~ "75 to 79", age <= 84 ~ "80 to 84",
    TRUE ~ "85 plus")),

  # GBD asthma incidence, children 0-17 (15 to 19 band applied to ages 15-17)
  "IHMEGBDc" = tibble::tibble(age = 0:99) |> dplyr::mutate(age_grp = dplyr::case_when(
    age == 0      ~ "<1 year",
    age == 1      ~ "12 to 23 months",
    age %in% 2:4  ~ "2 to 4",
    age <= 9      ~ "5 to 9",
    age <= 14     ~ "10 to 14",
    age <= 17     ~ "15 to 19",
    TRUE          ~ NA_character_)),

  # GBD asthma incidence, adults 18+ (15 to 19 band applied to ages 18-19)
  "IHMEGBDa" = tibble::tibble(age = 0:99) |> dplyr::mutate(age_grp = dplyr::case_when(
    age < 18  ~ NA_character_,
    age <= 19 ~ "15 to 19",
    age >= 95 ~ "95 plus",
    TRUE      ~ paste(age %/% 5 * 5, "to", age %/% 5 * 5 + 4))),   # 20 to 24 ... 90 to 94

  "CDC Wonder" = tibble::tibble(age = 0:99) |> dplyr::mutate(age_grp = dplyr::case_when(
    age < 1 ~ "< 1", age <= 4 ~ "1 to 4", age <= 14 ~ "5 to 14",
    age <= 24 ~ "15 to 24", age <= 34 ~ "25 to 34", age <= 44 ~ "35 to 44",
    age <= 54 ~ "45 to 54", age <= 64 ~ "55 to 64", age <= 74 ~ "65 to 74",
    age <= 84 ~ "75 to 84", TRUE ~ "85 plus")),

  "CDC Places" = tibble::tibble(age = 0:99) |>
    dplyr::mutate(age_grp = dplyr::if_else(age >= 18, "18 plus", NA_character_)),

  "CHIS_granular" = tibble::tibble(age = 0:99) |> dplyr::mutate(age_grp = dplyr::case_when(
    age <= 4 ~ "0 to 4", age <= 17 ~ "5 to 17",
    age <= 64 ~ "18 to 64", TRUE ~ "65 plus")),

  "CHIS_adult_aggregate" = tibble::tibble(age = 0:99) |>
    dplyr::mutate(age_grp = dplyr::if_else(age >= 18, "18 plus", NA_character_)),

  "CHIS_child_aggregate" = tibble::tibble(age = 0:99) |>
    dplyr::mutate(age_grp = dplyr::if_else(age <= 17, "0 to 17", NA_character_)),

  "HCAi" = tibble::tibble(age = 0:99) |>
    dplyr::mutate(age_grp = dplyr::if_else(age <= 17, "0 to 17", NA_character_))
)

# -----------------------------------------------------------------------------
# Minimum age (outcome_min_age is in config.R)
# -----------------------------------------------------------------------------

apply_min_age <- function(pop, otcm, age_lkp, tag) {
  min_age <- unname(outcome_min_age[otcm])
  if (is.na(min_age)) return(pop)

  split_bins <- age_lkp |>
    dplyr::filter(!is.na(age_grp)) |>
    dplyr::group_by(age_grp) |>
    dplyr::summarise(lo = min(age), hi = max(age), .groups = "drop") |>
    dplyr::filter(lo < min_age, hi >= min_age)

  if (nrow(split_bins) > 0) {
    message(sprintf("%s Min age %d splits bin(s) %s; bin-wide rate applied to ages %d+ only.",
                    tag, min_age, paste(split_bins$age_grp, collapse = ", "), min_age))
  }

  n_before <- nrow(pop)
  pop      <- dplyr::filter(pop, age >= min_age)
  message(sprintf("%s Restricted to ages %d+ (adult RR): %s persons excluded.",
                  tag, min_age, format(n_before - nrow(pop), big.mark = ",")))
  pop
}
