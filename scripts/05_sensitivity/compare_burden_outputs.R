# =============================================================================
# compare_burden_outputs.R — check that baseline_burden.R reproduces earlier
# results, by comparing two sets of burden outputs
#
# Two modes (set `a` and `b` below, or give them on the command line):
#   Files:   two all-scenarios totals files, e.g.
#              data/output/port_elec/burden_analysis/baseline_burden_all_scenarios_20261031_1215_burden_totals.csv
#              results/port_elec/burden_analysis/baseline_burden_all_scenarios_<timestamp>_burden_totals.csv
#   Folders: two burden output folders. Files are paired by name with the
#            run timestamp removed (…_20261031_1215_… -> …_<ts>_…), so every
#            output (totals, by_age, by_geo, by_county, …) is compared.
#
#   Rscript scripts/tools/compare_burden_outputs.R <a> <b>
#
# Rows are matched on the key columns present in the file (transport_run,
# scenario, run_id, rr_key, and any of county, geoid, rate_geoid, age_grp,
# race_grp, sex_grp). Numeric columns must agree within a relative tolerance
# (num_tol); text columns exactly; NA vs a value counts as a difference.
# With the same inputs, seed and n_sim, the Monte Carlo draws are the same,
# so results should agree to rounding.
#
# Writes to results/port_elec/comparisons/burden_<timestamp>/:
#   file_summary.csv     one row per file pair: rows, matched, only in A/B,
#                        rows with a difference, largest relative difference
#   column_summary.csv   per file and column: rows that differ, max abs/rel diff
#   differences_<file>.csv   differing rows, A and B side by side (up to max_diff_rows)
#   only_in_a_<file>.csv / only_in_b_<file>.csv   unmatched rows
# =============================================================================

library(dplyr)
library(readr)
library(purrr)

source("config.R")

# =============================================================================
# A. Settings
# =============================================================================

# Two files, or two folders
a <- "data/output/port_elec/burden_analysis"            # earlier results (A)
b <- file.path(results_root, "burden_analysis")         # this repo (B)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 2) { a <- args[1]; b <- args[2] }

# Folder mode: files to skip (regular expression). The cell-level files can be
# millions of rows; remove "cells_long" here to compare them too.
skip_pattern <- "cells_long"

key_candidates <- c("transport_run", "scenario", "run_id", "rr_key",
                    "county", "geoid", "rate_geoid", "age_grp", "race_grp", "sex_grp")

num_tol       <- 1e-9    # |a - b| > num_tol * max(1, |a|) counts as a difference
max_diff_rows <- 10000   # differing rows written per file

out_dir <- file.path(results_root, "comparisons",
                     paste0("burden_", format(Sys.time(), "%Y%m%d_%H%M")))

# =============================================================================
# B. Pair the files
# =============================================================================

strip_ts <- function(x) sub("_\\d{8}_\\d{4}(_|\\.)", "_<ts>\\1", x)

if (dir.exists(a) && dir.exists(b)) {
  fa <- list.files(a, pattern = "\\.csv$", full.names = TRUE)
  fb <- list.files(b, pattern = "\\.csv$", full.names = TRUE)
  if (nzchar(skip_pattern)) {
    fa <- fa[!grepl(skip_pattern, basename(fa))]
    fb <- fb[!grepl(skip_pattern, basename(fb))]
  }
  # Newest file per name (latest timestamp) in each folder
  newest <- function(f) tibble(file = f, name = strip_ts(basename(f))) |>
    arrange(name, desc(basename(file))) |> distinct(name, .keep_all = TRUE)
  pairs <- full_join(newest(fa), newest(fb), by = "name", suffix = c("_a", "_b"))
} else if (file.exists(a) && file.exists(b) && !dir.exists(a) && !dir.exists(b)) {
  pairs <- tibble(name = strip_ts(basename(b)), file_a = a, file_b = b)
} else {
  stop("`a` and `b` must both be existing files or both be existing folders:\n  ", a, "\n  ", b)
}

unpaired <- filter(pairs, is.na(file_a) | is.na(file_b))
if (nrow(unpaired) > 0) {
  message("Files without a partner (not compared):")
  for (i in seq_len(nrow(unpaired)))
    message("  ", unpaired$name[i], "  — only in ", if (is.na(unpaired$file_a[i])) "B" else "A")
}
pairs <- filter(pairs, !is.na(file_a), !is.na(file_b))
if (nrow(pairs) == 0) stop("No files to compare.")
message(sprintf("Comparing %d file pair(s).", nrow(pairs)))

# =============================================================================
# C. Compare one pair
# =============================================================================

read_txt <- function(f) read_csv(f, col_types = cols(.default = col_character()),
                                 na = c("", "NA"), show_col_types = FALSE, progress = FALSE)

is_num <- function(x) { x <- x[!is.na(x)]; length(x) > 0 && !anyNA(suppressWarnings(as.numeric(x))) }

compare_pair <- function(file_a, file_b, name) {
  A <- read_txt(file_a); B <- read_txt(file_b)

  # Empty outputs (e.g. by_race when no run is race-stratified)
  if (nrow(A) == 0 || nrow(B) == 0) {
    same <- nrow(A) == 0 && nrow(B) == 0
    return(list(
      file = tibble(file = name, file_a = basename(file_a), file_b = basename(file_b),
                    keys = NA_character_, rows_a = nrow(A), rows_b = nrow(B), matched = 0L,
                    only_in_a = nrow(A), only_in_b = nrow(B), rows_with_diff = 0L,
                    cols_only_in_a = "", cols_only_in_b = "", max_rel_diff = NA_real_,
                    identical = same),
      columns = tibble(file = character(), column = character(), type = character(),
                       n_differ = integer(), max_abs_diff = numeric(), max_rel_diff = numeric())))
  }

  keys <- intersect(key_candidates, intersect(names(A), names(B)))
  if (length(keys) == 0) stop(name, ": no key columns found.")

  dupA <- sum(duplicated(A[keys])); dupB <- sum(duplicated(B[keys]))
  if (dupA + dupB > 0)
    warning(name, ": duplicated keys (", dupA, " in A, ", dupB, " in B) — matches may fan out.")

  value_cols <- setdiff(intersect(names(A), names(B)), keys)
  num_cols   <- value_cols[map_lgl(value_cols, ~ is_num(A[[.x]]) || is_num(B[[.x]]))]

  only_a <- anti_join(A, B, by = keys)
  only_b <- anti_join(B, A, by = keys)
  m <- inner_join(A, B, by = keys, suffix = c("__a", "__b"), relationship = "many-to-many")

  flags <- list(); col_rows <- list()
  for (v in value_cols) {
    va <- m[[paste0(v, "__a")]]; vb <- m[[paste0(v, "__b")]]
    na_mis <- is.na(va) != is.na(vb)
    if (v %in% num_cols) {
      xa <- suppressWarnings(as.numeric(va)); xb <- suppressWarnings(as.numeric(vb))
      dd <- abs(xa - xb)
      rel <- dd / ifelse(abs(xa) > 0, abs(xa), NA)
      flags[[v]] <- na_mis | (!is.na(dd) & dd > num_tol * pmax(1, abs(xa)))
      col_rows[[v]] <- tibble(column = v, type = "numeric", n_differ = sum(flags[[v]]),
                              max_abs_diff = suppressWarnings(max(dd, na.rm = TRUE)),
                              max_rel_diff = suppressWarnings(max(rel, na.rm = TRUE)))
    } else {
      flags[[v]] <- na_mis | (!is.na(va) & !is.na(vb) & va != vb)
      col_rows[[v]] <- tibble(column = v, type = "text", n_differ = sum(flags[[v]]),
                              max_abs_diff = NA_real_, max_rel_diff = NA_real_)
    }
  }
  any_diff <- if (length(flags)) Reduce(`|`, flags) else logical(nrow(m))

  col_summary <- bind_rows(col_rows) |>
    mutate(across(c(max_abs_diff, max_rel_diff), ~ if_else(is.finite(.x), .x, NA_real_)),
           file = name, .before = 1)

  stem <- sub("\\.csv$", "", gsub("[^A-Za-z0-9_.-]", "", sub("_<ts>", "", name)))
  if (any(any_diff)) {
    diff_rows <- m[any_diff, ] |>
      select(all_of(keys), all_of(as.vector(rbind(paste0(value_cols, "__a"), paste0(value_cols, "__b"))))) |>
      rename_with(~ sub("__a$", "_A", sub("__b$", "_B", .x))) |>
      head(max_diff_rows)
    write_csv(diff_rows, file.path(out_dir, paste0("differences_", stem, ".csv")))
  }
  if (nrow(only_a)) write_csv(only_a, file.path(out_dir, paste0("only_in_a_", stem, ".csv")))
  if (nrow(only_b)) write_csv(only_b, file.path(out_dir, paste0("only_in_b_", stem, ".csv")))

  list(
    file = tibble(
      file = name, file_a = basename(file_a), file_b = basename(file_b),
      keys = paste(keys, collapse = ", "),
      rows_a = nrow(A), rows_b = nrow(B), matched = nrow(m),
      only_in_a = nrow(only_a), only_in_b = nrow(only_b),
      rows_with_diff = sum(any_diff),
      cols_only_in_a = paste(setdiff(names(A), names(B)), collapse = ", "),
      cols_only_in_b = paste(setdiff(names(B), names(A)), collapse = ", "),
      max_rel_diff = suppressWarnings(max(col_summary$max_rel_diff, na.rm = TRUE)),
      identical = nrow(only_a) == 0 && nrow(only_b) == 0 && !any(any_diff) &&
        setequal(names(A), names(B)) && dupA + dupB == 0
    ) |> mutate(max_rel_diff = if_else(is.finite(max_rel_diff), max_rel_diff, NA_real_)),
    columns = col_summary
  )
}

# =============================================================================
# D. Run and report
# =============================================================================

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

res <- pmap(pairs, function(name, file_a, file_b, ...) {
  message("  ", name)
  compare_pair(file_a, file_b, name)
})

file_summary   <- map(res, "file")    |> bind_rows()
column_summary <- map(res, "columns") |> bind_rows() |> filter(n_differ > 0)

write_csv(file_summary,   file.path(out_dir, "file_summary.csv"))
write_csv(column_summary, file.path(out_dir, "column_summary.csv"))
writeLines(c(paste("A:", normalizePath(a)), paste("B:", normalizePath(b)),
             paste("numeric tolerance (relative):", num_tol),
             paste("skipped (folder mode):", skip_pattern)),
           file.path(out_dir, "files_compared.txt"))

message("\n=== By file ===")
print(file_summary |> select(file, rows_a, rows_b, matched, only_in_a, only_in_b,
                             rows_with_diff, max_rel_diff, identical),
      n = Inf, width = Inf)

if (nrow(column_summary) > 0) {
  message("\n=== Columns that differ ===")
  print(column_summary, n = Inf, width = Inf)
}

if (all(file_summary$identical) && nrow(unpaired) == 0) {
  message("\nRESULT: all compared files are identical (within tolerance).")
} else {
  message("\nRESULT: differences found — see the tables above and the files in ", out_dir)
}
message("Saved comparison to ", out_dir)
