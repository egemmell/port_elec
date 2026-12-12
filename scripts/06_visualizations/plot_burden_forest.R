# =============================================================================
# plot_burden_forest.R — forest plot of attributable burden for every health
# outcome run, by source category and pollutant
#
# One panel per outcome run (run_id), each with its own y axis, because the
# number of cases differs by orders of magnitude between outcomes. The four
# source categories (all road traffic, port-related, non-port, passenger) run
# along the x axis, shared by all panels; pollutants are side by side within
# each category.
#
# Each estimate, from the study-area Monte Carlo draws of baseline_burden.R:
#   box   = 25th–75th percentiles (interquartile range)
#   line  = median
#   whiskers = 2.5th–97.5th percentiles (95% uncertainty interval)
#
# Input:  newest results/port_elec/burden_analysis/baseline_burden_all_scenarios_{timestamp}_burden_totals.csv
#         (written by baseline_burden.R; one transport run per file)
# Output: results/port_elec/burden_figures/burden_forest_categories_{metric}.png and .pdf
# =============================================================================

library(dplyr)
library(readr)
library(stringr)
library(forcats)
library(purrr)
library(ggplot2)
library(scales)

# =============================================================================
# A. Settings
# =============================================================================

output_dir <- "results/port_elec/burden_analysis"
fig_dir    <- "results/port_elec/burden_figures"

# Outcome runs, one panel each, in this order
runs <- c("run_01",
          "run_02",
          "run_14s",
          "run_18",
          "run_11s2",
          "run_22",
          "run_24",
          "run_25")

metric <- "cases"      # "cases" (attributable cases) or "rate" (per 100,000)

# Source categories (scenario name in the burden outputs -> label), top to bottom
main_cats <- c(
  road_total  = "All road traffic",
  PortRelated = "Port-related",
  NonPort     = "Non-port",
  Passenger   = "Passenger"
)

pollutant_labels <- c(TotalPM25 = "PM2.5", NO2 = "NO2", BC = "BC")
pollutant_cols   <- c("PM2.5" = "#E69F00", "NO2" = "#0072B2", "BC" = "#009E73")  # Okabe–Ito
pollutant_line   <- c("PM2.5" = "#8A5F00", "NO2" = "#003F66", "BC" = "#00573F")  # darker, box outlines
pollutant_expr   <- c("PM2.5" = expression(PM[2.5]), "NO2" = expression(NO[2]), "BC" = "BC")

label_values <- TRUE   # print the median next to each box
label_sig    <- 2      # significant figures below 100 (>= 100: whole numbers)
label_size   <- 2.2    # mm (labels are vertical, above each whisker)

n_col        <- 4      # panels per row
panel_height <- 3.0    # inches per row of panels
fig_width    <- 15     # inches

dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# =============================================================================
# B. Load the newest all-scenarios totals file
# =============================================================================

f <- list.files(output_dir,
                pattern = "^baseline_burden_all_scenarios_\\d{8}_\\d{4}_burden_totals\\.csv$",
                full.names = TRUE) |>
  sort() |>
  tail(1)
if (length(f) == 0) stop("No all-scenarios burden_totals file found in ", output_dir)
message("Reading ", basename(f))

totals <- read_csv(f, show_col_types = FALSE)

cols <- if (metric == "rate") {
  c(est = "rate_per_100k", lo = "rate_per_100k_low", hi = "rate_per_100k_high",
    q25 = "rate_per_100k_p25", q75 = "rate_per_100k_p75")
} else {
  c(est = "y_central", lo = "y_lower", hi = "y_upper", q25 = "y_p25", q75 = "y_p75")
}
miss <- setdiff(cols, names(totals))
if (length(miss) > 0)
  stop("Columns missing from ", basename(f), ": ", paste(miss, collapse = ", "),
       " — re-run baseline_burden.R.")

if ("transport_run" %in% names(totals) && n_distinct(totals$transport_run) > 1)
  stop("The file holds several transport runs (", paste(unique(totals$transport_run), collapse = ", "),
       "); set burden_runs to one run in config.R and re-run baseline_burden.R.")

missing_runs <- setdiff(runs, unique(totals$run_id))
if (length(missing_runs) > 0) warning("Runs not in the file: ", paste(missing_runs, collapse = ", "))

# =============================================================================
# C. Prepare plotting data
# =============================================================================

d <- totals |>
  filter(run_id %in% runs, scenario %in% names(main_cats)) |>
  mutate(
    est = .data[[cols[["est"]]]], lo  = .data[[cols[["lo"]]]], hi = .data[[cols[["hi"]]]],
    q25 = .data[[cols[["q25"]]]], q75 = .data[[cols[["q75"]]]],
    source_lbl = factor(unname(main_cats[scenario]), levels = main_cats),        # first category on the left
    pollutant  = factor(unname(pollutant_labels[rr_key]), levels = names(pollutant_cols)),
    panel      = sprintf("%s\n%s | %s (%s level)", otcm_nm, run_id, source, geolevl)
  )
if (nrow(d) == 0) stop("Nothing to plot: none of the runs / source categories are in ", basename(f))

# Panels in the order of `runs`
panel_order <- d |> distinct(run_id, panel) |> arrange(match(run_id, runs)) |> pull(panel)
d <- mutate(d, panel = factor(panel, levels = panel_order))

# Median labels: whole numbers with commas from 100 up, otherwise label_sig
# significant figures (1,234 / 45 / 3.0 / 0.052)
fmt_value <- function(x) vapply(x, function(v) {
  if (is.na(v)) return(NA_character_)
  if (abs(v) >= 100) return(format(round(v), big.mark = ",", scientific = FALSE, trim = TRUE))
  sub("\\.$", "", formatC(v, digits = label_sig, format = "fg", flag = "#"))
}, character(1))

# Horizontal positions, computed per panel so the pollutants each outcome has
# are centred on their category (PM2.5 left, then NO2, then BC). Boxes and
# median labels share these positions.
dodge_w <- 0.8                                    # share of a category used by the boxes
box_w   <- 0.85 * dodge_w / nlevels(d$pollutant)  # same box height in every panel
d <- d |>
  group_by(panel) |>
  mutate(n_p   = n_distinct(pollutant),
         pol_i = dense_rank(as.integer(pollutant))) |>
  ungroup() |>
  mutate(x_pos = as.integer(source_lbl) + (pol_i - (n_p + 1) / 2) * dodge_w / n_p)

n_draws <- if ("n_sim" %in% names(d)) format(unique(na.omit(d$n_sim))[1], big.mark = ",") else "1,000"

caption <- paste(c(
  sprintf("Boxes: 25th–75th percentiles of %s Monte Carlo draws; line: median; whiskers: 2.5th–97.5th percentiles.%s",
          n_draws, if (label_values) " Numbers: medians." else ""),
  if (any(d$lo <= 0, na.rm = TRUE))
    "Lower bounds at or below zero arise where the relative-risk interval includes no effect.",
  "Not every outcome has a relative risk for every pollutant. Each panel has its own y axis.",
  "Pollutant estimates overlap (BC is part of PM2.5) and must not be summed."
), collapse = "\n")

# =============================================================================
# D. Plot
# =============================================================================

# ggplot2 4.0.0 replaced geom_boxplot(fatten = ) with median.linewidth =
median_arg <- if (utils::packageVersion("ggplot2") >= "4.0.0") {
  list(median.linewidth = 0.35 * 2.5)
} else {
  list(fatten = 2.5)
}

p <- ggplot(d, aes(x = x_pos, fill = pollutant)) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
  do.call(geom_boxplot, c(list(
    aes(ymin = lo, lower = q25, middle = est, upper = q75, ymax = hi,
        group = interaction(pollutant, source_lbl, panel),   # one box per panel x source x pollutant
        colour = pollutant),
    stat = "identity", orientation = "x", width = box_w,
    linewidth = 0.35), median_arg)) +
  { if (label_values)
    geom_text(aes(y = hi, label = fmt_value(est)), angle = 90,
              hjust = -0.15, size = label_size, colour = "grey20") } +
  scale_x_continuous(breaks = seq_along(levels(d$source_lbl)),
                     labels = str_wrap(levels(d$source_lbl), 10),
                     limits = c(0.5, nlevels(d$source_lbl) + 0.5), expand = c(0, 0)) +
  facet_wrap(~ panel, scales = "free_y", ncol = n_col) +
  scale_fill_manual(values = pollutant_cols, breaks = names(pollutant_cols),
                    labels = pollutant_expr, name = NULL, drop = TRUE) +
  scale_colour_manual(values = pollutant_line, breaks = names(pollutant_line),
                      labels = pollutant_expr, name = NULL, drop = TRUE) +
  scale_y_continuous(labels = label_comma(accuracy = NULL),
                     expand = expansion(mult = c(0.03, if (label_values) 0.18 else 0.04))) +
  labs(
    title    = "Attributable burden of road-traffic pollutants, by health outcome and source category",
    subtitle = "Study area total, baseline concentrations",
    y = if (metric == "rate") "Attributable cases per 100,000" else "Attributable cases",
    x = NULL, caption = caption
  ) +
  theme_minimal(base_size = 10) +
  theme(
    plot.title            = element_text(face = "bold"),
    plot.title.position   = "plot",
    plot.caption.position = "plot",
    plot.subtitle         = element_text(colour = "grey35"),
    plot.caption          = element_text(colour = "grey40", hjust = 0, size = 8),
    strip.text            = element_text(hjust = 0, face = "bold", size = 8.5),
    panel.grid.major.x    = element_blank(),
    panel.grid.minor      = element_blank(),
    panel.spacing.x       = unit(1.2, "lines"),
    panel.spacing.y       = unit(1.0, "lines"),
    legend.position       = "top",
    plot.background       = element_rect(fill = "white", colour = NA)
  )

fig_height <- 1.8 + panel_height * ceiling(nlevels(d$panel) / n_col)

# =============================================================================
# E. Save
# =============================================================================

# PDF device that renders "–": cairo_pdf(), else (macOS without XQuartz) the
# Quartz PDF device, else base pdf() with "–" replaced by "-"
open_pdf <- function(file, width, height) {
  ok <- tryCatch({
    suppressWarnings(cairo_pdf(file, width = width, height = height))
    names(dev.cur()) == "cairo_pdf"
  }, error = function(e) FALSE)
  if (ok) return("cairo")
  if (Sys.info()[["sysname"]] == "Darwin") {
    grDevices::quartz(type = "pdf", file = file, width = width, height = height)
    return("quartz")
  }
  pdf(file, width = width, height = height)
  "pdf"
}

stem  <- sprintf("burden_forest_categories_%s", metric)
f_png <- file.path(fig_dir, paste0(stem, ".png"))
ggsave(f_png, p, width = fig_width, height = fig_height, dpi = 300, bg = "white")
message("Saved ", f_png)

f_pdf    <- file.path(fig_dir, paste0(stem, ".pdf"))
dev_used <- open_pdf(f_pdf, width = fig_width, height = fig_height)
print(if (dev_used == "pdf") p + labs(caption = gsub("–", "-", caption)) else p)
invisible(dev.off())
message("Saved ", f_pdf, " (", dev_used, " PDF device)")

if (interactive()) print(p)   # show in the viewer
