# =============================================================================
# compare_baseline_outcomes.R — compare two combined baseline outcome files
# (e.g. the original all_baseline_outcomes_imputed_10302026.csv and one
# rebuilt with this repo)
#
# Set file_a and file_b below, or give them on the command line:
#   Rscript scripts/tools/compare_baseline_outcomes.R <file_a> <file_b>
#
# Rows are matched on key_cols (one rate per geography x age x sex x race x
# outcome x source x year). For matched rows, numeric columns are compared
# with a tolerance, text columns exactly; NA vs a value counts as a
# difference, NA vs NA does not.
#
# Prints a summary and writes to results/port_elec/comparisons/outcomes_<timestamp>/:
#   summary_by_outcome.csv   rows in A, in B, matched, only in A/B, rows with
#                            any difference, largest differences, per
#                            outcome x source x geolevl
#   column_summary.csv       per column: rows that differ, max abs/rel diff
#   differences.csv          every matched row with a difference (A and B values)
#   only_in_a.csv, only_in_b.csv   unmatched rows
#   duplicate_keys.csv       keys appearing more than once in either file
# =============================================================================

library(dplyr)
library(tidyr)
library(readr)
library(purrr)

source("config.R")

# =============================================================================
# A. Settings
# =============================================================================

file_a  <- "data/raw/sensitivity_data/all_baseline_outcomes_imputed_10302026.csv"   # e.g. your original
file_b  <- all_outcomes_file                                                     # rebuilt with this repo
label_a <- "A"
label_b <- "B"

args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 2) { file_a <- args[1]; file_b <- args[2] }

key_cols <- c("otcm_nm", "source", "geolevl", "geoid", "age_grp", "sex_grp", "race_grp", "year")

num_tol  <- 1e-9   # numeric values differ if |a - b| > num_tol * max(1, |a|)  (relative, ~ rounding)

out_dir <- file.path(results_root, "comparisons",
                     paste0("outcomes_", format(Sys.time(), "%Y%m%d_%H%M")))

# =============================================================================
# B. Read (everything as text, so nothing is changed by type guessing)
# =============================================================================

read_outcomes <- function(f) {
  if (!file.exists(f)) stop("File not found: ", f)
  read_csv(f, col_types = cols(.default = col_character()), na = c("", "NA"),
           show_col_types = FALSE)
}

a <- read_outcomes(file_a)
b <- read_outcomes(file_b)
message(sprintf("%s: %s (%s rows, %d columns)", label_a, file_a, format(nrow(a), big.mark = ","), ncol(a)))
message(sprintf("%s: %s (%s rows, %d columns)", label_b, file_b, format(nrow(b), big.mark = ","), ncol(b)))

miss_keys <- setdiff(key_cols, intersect(names(a), names(b)))
if (length(miss_keys) > 0) stop("Key column(s) missing from a file: ", paste(miss_keys, collapse = ", "))

only_cols_a <- setdiff(names(a), names(b))
only_cols_b <- setdiff(names(b), names(a))
if (length(only_cols_a)) message("Columns only in ", label_a, ": ", paste(only_cols_a, collapse = ", "))
if (length(only_cols_b)) message("Columns only in ", label_b, ": ", paste(only_cols_b, collapse = ", "))

value_cols <- setdiff(intersect(names(a), names(b)), key_cols)

# Numeric = every non-missing value in both files parses as a number
is_num <- function(x) { x <- x[!is.na(x)]; length(x) > 0 && !anyNA(suppressWarnings(as.numeric(x))) }
num_cols <- value_cols[map_lgl(value_cols, ~ is_num(a[[.x]]) && is_num(b[[.x]]))]
txt_cols <- setdiff(value_cols, num_cols)

# =============================================================================
# C. Keys: duplicates and unmatched rows
# =============================================================================

dup_keys <- bind_rows(
  a |> count(across(all_of(key_cols))) |> filter(n > 1) |> mutate(file = label_a),
  b |> count(across(all_of(key_cols))) |> filter(n > 1) |> mutate(file = label_b)
)
if (nrow(dup_keys) > 0)
  warning(nrow(dup_keys), " duplicated key(s) — matched rows for these keys fan out; see duplicate_keys.csv")

only_a <- anti_join(a, b, by = key_cols)
only_b <- anti_join(b, a, by = key_cols)

# =============================================================================
# D. Matched rows: compare values
# =============================================================================

m <- inner_join(a, b, by = key_cols, suffix = c("__a", "__b"), relationship = "many-to-many")

diff_flag <- list()
abs_diff  <- list()
for (v in value_cols) {
  va <- m[[paste0(v, "__a")]]; vb <- m[[paste0(v, "__b")]]
  na_mismatch <- is.na(va) != is.na(vb)
  if (v %in% num_cols) {
    na_ <- as.numeric(va); nb_ <- as.numeric(vb)
    d   <- abs(na_ - nb_)
    diff_flag[[v]] <- na_mismatch | (!is.na(d) & d > num_tol * pmax(1, abs(na_)))
    abs_diff[[v]]  <- d
  } else {
    diff_flag[[v]] <- na_mismatch | (!is.na(va) & !is.na(vb) & va != vb)
  }
}
any_diff <- if (length(diff_flag)) Reduce(`|`, diff_flag) else rep(FALSE, nrow(m))

column_summary <- tibble(
  column     = value_cols,
  type       = if_else(value_cols %in% num_cols, "numeric", "text"),
  n_differ   = map_int(value_cols, ~ sum(diff_flag[[.x]])),
  n_na_mismatch = map_int(value_cols, ~ sum(is.na(m[[paste0(.x, "__a")]]) != is.na(m[[paste0(.x, "__b")]]))),
  max_abs_diff = map_dbl(value_cols, ~ if (.x %in% num_cols) suppressWarnings(max(abs_diff[[.x]], na.rm = TRUE)) else NA_real_),
  max_rel_diff = map_dbl(value_cols, ~ if (.x %in% num_cols) {
    a_ <- abs(as.numeric(m[[paste0(.x, "__a")]]))
    suppressWarnings(max(abs_diff[[.x]] / ifelse(a_ > 0, a_, NA), na.rm = TRUE))
  } else NA_real_)
) |>
  mutate(across(c(max_abs_diff, max_rel_diff), ~ if_else(is.finite(.x), .x, NA_real_)))

differences <- m[any_diff, ] |>
  select(all_of(key_cols), all_of(as.vector(rbind(paste0(value_cols, "__a"), paste0(value_cols, "__b"))))) |>
  rename_with(~ sub("__a$", paste0("_", label_a), sub("__b$", paste0("_", label_b), .x)))

# =============================================================================
# E. Summary by outcome x source x geography level
# =============================================================================

grp <- c("otcm_nm", "source", "geolevl")
mx_d <- if ("mx" %in% num_cols) abs_diff[["mx"]] else rep(NA_real_, nrow(m))

summary_by_outcome <- full_join(
  count(a, across(all_of(grp)), name = paste0("rows_", label_a)),
  count(b, across(all_of(grp)), name = paste0("rows_", label_b)), by = grp
) |>
  full_join(m |> mutate(any_diff = any_diff, mx_abs_diff = mx_d) |>
              group_by(across(all_of(grp))) |>
              summarise(matched = n(), rows_with_diff = sum(any_diff),
                        max_mx_abs_diff = suppressWarnings(max(mx_abs_diff, na.rm = TRUE)),
                        .groups = "drop"), by = grp) |>
  full_join(count(only_a, across(all_of(grp)), name = paste0("only_in_", label_a)), by = grp) |>
  full_join(count(only_b, across(all_of(grp)), name = paste0("only_in_", label_b)), by = grp) |>
  mutate(across(where(is.integer), ~ coalesce(.x, 0L)),
         max_mx_abs_diff = if_else(is.finite(max_mx_abs_diff), max_mx_abs_diff, NA_real_)) |>
  arrange(across(all_of(grp)))

# =============================================================================
# F. Report and write
# =============================================================================

identical_files <- nrow(only_a) == 0 && nrow(only_b) == 0 && !any(any_diff) &&
  length(only_cols_a) == 0 && length(only_cols_b) == 0 && nrow(dup_keys) == 0

message("\n=== By outcome x source x geography level ===")
print(summary_by_outcome, n = Inf, width = Inf)

message("\n=== By column (matched rows) ===")
print(column_summary, n = Inf, width = Inf)

message(sprintf("\nMatched rows: %s | only in %s: %s | only in %s: %s | matched rows with a difference: %s",
                format(nrow(m), big.mark = ","), label_a, format(nrow(only_a), big.mark = ","),
                label_b, format(nrow(only_b), big.mark = ","), format(sum(any_diff), big.mark = ",")))

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write_csv(summary_by_outcome, file.path(out_dir, "summary_by_outcome.csv"))
write_csv(column_summary,     file.path(out_dir, "column_summary.csv"))
write_csv(differences,        file.path(out_dir, "differences.csv"))
write_csv(only_a,             file.path(out_dir, "only_in_a.csv"))
write_csv(only_b,             file.path(out_dir, "only_in_b.csv"))
write_csv(dup_keys,           file.path(out_dir, "duplicate_keys.csv"))
writeLines(c(paste("A:", normalizePath(file_a)), paste("B:", normalizePath(file_b)),
             paste("numeric tolerance (relative):", num_tol),
             paste("result:", if (identical_files) "IDENTICAL (within tolerance)" else "DIFFERENT")),
           file.path(out_dir, "files_compared.txt"))

if (identical_files) {
  message("\nRESULT: the files are identical (within tolerance).")
} else {
  message("\nRESULT: the files differ — see the tables above and the files in ", out_dir)
}
message("Saved comparison to ", out_dir)
