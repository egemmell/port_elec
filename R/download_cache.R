# =============================================================================
# R/download_cache.R — download a raw dataset once and keep it in data/raw/
# (sourced by config.R)
#
# cached_download(file, download) returns the data in `file`. If the file is
# missing, it calls download() (a function returning a data frame), saves the
# result to `file` and then reads it back, so the first run and every later
# run use the same saved data.
#
# All columns are read as text (the scripts convert the columns they use, as
# they did with the API results); missing values are saved as empty cells.
# Delete the file to download the data again.
# =============================================================================

cached_download <- function(file, download) {
  if (!file.exists(file)) {
    message("No saved copy at ", file, " — downloading...")
    d <- download()
    if (nrow(d) == 0) stop("Download returned no rows; nothing saved to ", file)
    dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
    readr::write_csv(d, file, na = "")
    message(sprintf("Saved %d rows to %s", nrow(d), file))
  } else {
    message("Reading saved copy: ", file)
  }
  d <- readr::read_csv(file, col_types = readr::cols(.default = readr::col_character()),
                       na = "", locale = readr::locale(encoding = "UTF-8"),
                       show_col_types = FALSE)
  tibble::as_tibble(as.data.frame(d))   # plain tibble, without readr's spec attributes
}
