# =============================================================================
# plot_burden_bars.R — grouped bar charts of attributable burden
#
# Three separate figures per run, because the ranges differ so much:
#   1. Source categories              road_total, PortRelated, NonPort, Passenger
#   2. Individual ports and airports  oakland, richmond, sfo, ..., Unknown gateway
#   3. Shared between two gateways    oaklandredwood, ... (activity attributed to
#                                     both gateways jointly — NOT the sum of the two)
# Horizontal, one box (or bar) per pollutant, from the study-area Monte
# Carlo draws (n_sim in baseline_burden.R). plot_style = "box": box = 25th–75th percentiles, line = median,
# whiskers = 2.5th–97.5th. plot_style = "bars": bar = median, error bars =
# 2.5th–97.5th. The gateway figures are wider than the categories figure so
# short boxes/bars stay visible.
#
# Axis scale: "linear" (default), "log10", "sqrt" or "pseudo_log", set once
# for all figures (x_transform), separately per figure (`figures`), or for a
# single run and figure (`axis_overrides`); all in section A.
# Non-linear figures get a _{transform} suffix on the file names, so they do
# not overwrite the linear figures.
#
# Port-related = 9 single gateways + 4 shared pairs + Unknown gateway
# (verified against the burden outputs: additive to within ~0.1%).
#
# Caption: for pollutants whose 95% UI reaches zero or below in any plotted
# scenario, the caption explains why and gives the probability of additional
# cases (share of Monte Carlo draws with attributable cases > 0; prob_positive
# from baseline_burden.R).
#
# Input:  newest results/port_elec/burden_analysis/baseline_burden_all_scenarios_{timestamp}_burden_totals.csv
#         (written by baseline_burden.R; one transport run per file, burden_runs in config.R)
# Output: results/port_elec/burden_figures/burden_bars_{figure}_{run}_{metric}[_{transform}].png
#         results/port_elec/burden_figures/burden_bars_{figure}_{metric}[_{transform}].pdf (all runs, one per page)
#         {figure} = categories, gateways, pairs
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

runs   <- c("run_01", 
            "run_02", 
            #"run_04", 
            #"run_11", 
            #"run_11s", 
            "run_11s2", 
            #"run_14", 
            "run_14s", 
            "run_18", 
            "run_22",
            "run_24",
            "run_25")
metric <- "cases"     # "cases" (attributable cases) or "rate" (per 100,000)

# "box":  box = 25th–75th percentiles, line = median, whiskers = 2.5th–97.5th
#         (needs y_p25 / y_p75 columns from baseline_burden.R, see section B)
# "bars": bar = median, error bars = 2.5th–97.5th
plot_style <- "box"

# Axis scale for attributable cases / rates. These are the defaults for every
# figure; any figure can override them in `figures` below (transform,
# log_floor, pseudo_log_sigma).
#   "linear"     untransformed (default)
#   "log10"      log scale. Zero and negative values cannot be shown, so any
#                value below `log_floor` (including lower bounds <= 0) is drawn
#                at log_floor and the caption says so; the printed numbers stay
#                the true medians. With plot_style = "bars" the medians are
#                drawn as points, because bars have no zero baseline on a log axis.
#   "sqrt"       square-root scale; negative values are drawn at 0
#   "pseudo_log" signed log (asinh-type): linear within ±pseudo_log_sigma of 0,
#                logarithmic beyond; shows zero and negative values as they are
x_transform      <- "linear"
log_floor        <- NA   # log10 only: NA = one decade below the smallest positive median in each figure
pseudo_log_sigma <- 1    # pseudo_log only: half-width of the linear region around 0
# (in cases or per 100,000; lower it if most medians are < 1)

# Scenario name in the burden outputs -> display label, by panel
main_cats <- c(
  road_total  = "All road traffic",
  PortRelated = "Port-related",
  NonPort     = "Non-port",
  Passenger   = "Passenger"
)

gateways <- c(
  oakland      = "Oakland",
  richmond     = "Richmond",
  sanfrancisco = "San Francisco",
  redwood      = "Redwood City",
  carquinez    = "Carquinez Strait",
  martinez     = "Martinez",
  selby        = "Selby",
  sfo          = "SFO airport",
  sanjose      = "San José airport",
  Unknown      = "Unknown gateway"
)

include_pairs <- FALSE     # make the shared-gateway figure (separate activity, not the sum of the members)
pairs <- c(
  oaklandredwood      = "Oakland & Redwood City",
  oaklandsanfrancisco = "Oakland & San Francisco",
  carquinezredwood    = "Carquinez & Redwood City",
  sanjosesfo          = "San José & SFO"
)

pollutant_labels <- c(TotalPM25 = "PM2.5", NO2 = "NO2", BC = "BC")
pollutant_cols   <- c("PM2.5" = "#E69F00", "NO2" = "#0072B2", "BC" = "#009E73")  # Okabe–Ito
pollutant_line   <- c("PM2.5" = "#8A5F00", "NO2" = "#003F66", "BC" = "#00573F")  # darker, box outlines
pollutant_expr   <- c("PM2.5" = expression(PM[2.5]), "NO2" = expression(NO[2]), "BC" = "BC")

# Print the median above each bar
label_values <- TRUE
label_sig    <- 2       # significant figures for values below 100 (>= 100: whole numbers)
label_size   <- 2.6     # text size in mm

# One figure per panel: file stem, title ending, width (inches). The gateway
# figures are wider so the short bars are longer and easier to see.
# Axis scale per figure: transform, log_floor and pseudo_log_sigma. NULL (or
# leaving the field out) uses the defaults above (x_transform, log_floor,
# pseudo_log_sigma). Example: transform = "log10" for the gateways only.
figures <- list(
  "Source categories" = list(
    stem = "categories", width = 10,
    title = "attributable to road-traffic pollutants, by source category",
    transform = NULL, log_floor = NULL, pseudo_log_sigma = NULL),
  "Individual ports and airports" = list(
    stem = "gateways", width = 14,
    title = "attributable to pollutants from individual ports and airports",
    transform = "log10", log_floor = NULL, pseudo_log_sigma = NULL),
  "Shared between two gateways" = list(
    stem = "pairs", width = 14,
    title = "attributable to pollutants from activity shared between two gateways",
    note  = "Shared activity is attributed to both gateways jointly; it is not the sum of the two gateways.",
    transform = NULL, log_floor = NULL, pseudo_log_sigma = NULL)
)
row_height <- 0.42      # inches per source row; figure height = 2.6 + rows x this

# Per-run overrides of the figure axis settings, by run and figure stem
# (categories, gateways, pairs). They take precedence over `figures` and the
# defaults. None at present: every run uses its figure's setting.
# Example: list(run_18 = list(gateways = list(transform = "pseudo_log", pseudo_log_sigma = 1e-4)))
axis_overrides <- list()
# Axis settings for one figure: its own values where given, else the defaults
`%||%` <- function(a, b) if (is.null(a)) b else a
# Precedence: axis_overrides[[run]][[stem]] > figures > defaults
axis_settings <- function(fig, rid = NULL) {
  ov <- if (is.null(rid)) NULL else axis_overrides[[rid]][[fig$stem]]
  ax <- list(
    transform = ov$transform        %||% fig$transform        %||% x_transform,
    log_floor = ov$log_floor        %||% fig$log_floor        %||% log_floor,
    sigma     = ov$pseudo_log_sigma %||% fig$pseudo_log_sigma %||% pseudo_log_sigma
  )
  ax$transform <- match.arg(ax$transform, c("linear", "log10", "sqrt", "pseudo_log"))
  if (ax$transform == "log10" && !is.na(ax$log_floor) && ax$log_floor <= 0)
    stop(fig$stem, ": log_floor must be positive (or NA for automatic).")
  if (ax$transform == "pseudo_log" && !(is.finite(ax$sigma) && ax$sigma > 0))
    stop(fig$stem, ": pseudo_log_sigma must be positive.")
  ax
}
# Check every figure's settings, and every override, up front
invisible(lapply(figures, axis_settings))
for (rid in names(axis_overrides)) {
  bad <- setdiff(names(axis_overrides[[rid]]), map_chr(figures, "stem"))
  if (length(bad) > 0)
    stop("axis_overrides$", rid, ": unknown figure stem(s) ", paste(bad, collapse = ", "),
         " (use ", paste(map_chr(figures, "stem"), collapse = ", "), ")")
  for (fig in figures) axis_settings(fig, rid)
}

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

if (!"prob_positive" %in% names(totals)) {
  message("No prob_positive column in ", basename(f),
          " — re-run baseline_burden.R to add probabilities to the captions.")
  totals$prob_positive <- NA_real_
}

# Interquartile columns for the box plots (added to summ_mat() in baseline_burden.R)
iqr_cols <- if (metric == "rate") c("rate_per_100k_p25", "rate_per_100k_p75") else c("y_p25", "y_p75")
if (plot_style == "box" && !all(iqr_cols %in% names(totals)))
  stop("plot_style = \"box\" needs columns ", paste(iqr_cols, collapse = " and "),
       " in ", basename(f), ". Add the 25th/75th percentiles to summ_mat() in ",
       "baseline_burden.R and re-run it, or set plot_style <- \"bars\".")

# =============================================================================
# C. Prepare plotting data
# =============================================================================

panels <- list(
  "Source categories"             = main_cats,
  "Individual ports and airports" = gateways
)
if (include_pairs) panels[["Shared between two gateways"]] <- pairs

scen_lookup <- imap_dfr(panels, function(lbls, panel) {
  tibble(scenario = names(lbls), scenario_lbl = unname(lbls), panel = panel,
         fixed_order = seq_along(lbls))
})

not_plotted <- setdiff(unique(totals$scenario), scen_lookup$scenario)
if (length(not_plotted) > 0)
  message("Scenarios in the file but not plotted: ", paste(not_plotted, collapse = ", "))

missing_runs <- setdiff(runs, unique(totals$run_id))
if (length(missing_runs) > 0)
  warning("Runs not in the file: ", paste(missing_runs, collapse = ", "))

plot_df <- totals |>
  filter(run_id %in% runs) |>
  inner_join(scen_lookup, by = "scenario") |>
  mutate(
    pollutant = factor(unname(pollutant_labels[rr_key]), levels = names(pollutant_cols)),
    panel     = factor(panel, levels = names(panels)),
    est       = if (metric == "rate") rate_per_100k      else y_central,
    lo        = if (metric == "rate") rate_per_100k_low  else y_lower,
    hi        = if (metric == "rate") rate_per_100k_high else y_upper,
    q25       = if (plot_style != "box") NA_real_ else .data[[iqr_cols[1]]],
    q75       = if (plot_style != "box") NA_real_ else .data[[iqr_cols[2]]]
  )

y_title <- paste0(
  if (metric == "rate") "Attributable cases per 100,000" else "Attributable cases",
  if (plot_style == "box") "\n(Monte Carlo median, interquartile range and 95% UI)"
  else "\n(Monte Carlo median, 95% UI)"
)

# Probability of a positive effect, two decimals; extremes shown as >0.99 / <0.01
fmt_p <- function(p) case_when(is.na(p)   ~ "n/a",
                               p >= 0.995 ~ ">0.99",
                               p <  0.005 ~ "<0.01",
                               TRUE       ~ sprintf("%.2f", p))

# Median labels: whole numbers with commas from 100 up, otherwise `label_sig`
# significant figures (e.g. 1,234 / 45 / 3.0 / 0.052)
fmt_value <- function(x) {
  vapply(x, function(v) {
    if (is.na(v)) return(NA_character_)
    if (abs(v) >= 100) return(format(round(v), big.mark = ",", scientific = FALSE, trim = TRUE))
    sub("\\.$", "", formatC(v, digits = label_sig, format = "fg", flag = "#"))   # keeps 3.0, 0.050
  }, character(1))
}

# Subtitle: baseline health data source (the `source` column, e.g. USALEEP or
# IHME) with its geographic level
rates_label <- function(d) {
  srcs <- unique(d$source)
  if (length(srcs) > 1)
    warning(d$run_id[1], ": more than one baseline source in this run: ", paste(srcs, collapse = ", "))
  sprintf("Baseline rates: %s (%s level)", paste(srcs, collapse = "/"), d$geolevl[1])
}

# Number of draws for the caption: the n_sim column written by baseline_burden.R,
# or 1,000 for files from before that column existed
draws_txt <- function(d) {
  n <- if ("n_sim" %in% names(d) && any(!is.na(d$n_sim))) unique(na.omit(d$n_sim)) else 1000
  if (length(n) > 1) warning(d$run_id[1], ": several n_sim values in one run: ", paste(n, collapse = ", "))
  format(n[1], big.mark = ",", trim = TRUE)
}

# Caption for one run. The zero-bound note and the probability line appear
# only for pollutants whose lower bound is at or below zero in any plotted
# scenario of this run.
make_caption <- function(d, rid, ax) {
  
  lines <- paste0(
    if (plot_style == "box")
      sprintf("Boxes: 25th–75th percentiles of %s Monte Carlo draws; line: median; whiskers: 2.5th–97.5th percentiles.",
              draws_txt(d))
    else
      paste0(if (ax$transform == "log10") "Points" else "Bars",   # log10: points, see plot_run()
             sprintf(": median of %s Monte Carlo draws; error bars: 2.5th–97.5th percentiles.",
                     draws_txt(d))),
    if (label_values) " Numbers: medians." else "")
  
  at_zero <- d |>
    group_by(pollutant) |>
    summarise(reaches_zero = any(lo <= 0, na.rm = TRUE), .groups = "drop") |>
    filter(reaches_zero) |>
    pull(pollutant)
  
  if (length(at_zero) > 0) {
    lines <- c(lines,
               "Lower bounds at or below zero arise where the relative-risk interval includes no effect.")
    
    # prob_positive should be the same for every source within a pollutant;
    # spread is computed before the median, which replaces it
    ppos <- d |>
      filter(pollutant %in% at_zero) |>
      group_by(pollutant) |>
      summarise(
        spread = if (all(is.na(prob_positive))) NA_real_
        else diff(range(prob_positive, na.rm = TRUE)),
        p      = if (all(is.na(prob_positive))) NA_real_
        else median(prob_positive, na.rm = TRUE),
        .groups = "drop"
      ) |>
      arrange(pollutant)
    
    if (any(ppos$spread > 0.01, na.rm = TRUE))
      warning(rid, ": prob_positive differs across sources — check the inputs.")
    
    if (any(!is.na(ppos$p))) {
      lines <- c(lines, paste0(
        "Probability of additional cases (share of draws with attributable cases > 0): ",
        paste(sprintf("%s %s", ppos$pollutant, fmt_p(ppos$p)), collapse = "; "), "."
      ))
    }
  }
  
  lines <- c(lines, "Pollutant estimates overlap (BC is part of PM2.5) and must not be summed.")
  paste(lines, collapse = "\n")
}

# -----------------------------------------------------------------------------
# Axis transformation
# -----------------------------------------------------------------------------

# Everything below takes `ax`, one figure's axis settings from axis_settings()

# Breaks at 0 and ±1, 3, 10, 30, ... starting from sigma (the default breaks
# for pseudo_log are evenly spaced and bunch up near zero)
breaks_pseudo_log <- function(sigma) {
  function(lims) {
    m <- max(abs(lims), na.rm = TRUE)
    if (!is.finite(m) || m <= 0) return(0)
    k <- seq(floor(log10(sigma)), ceiling(log10(m)))
    # 1 and 3 per decade; when the axis spans many decades, powers of ten only,
    # starting one decade above sigma so the labels next to 0 do not overlap
    b <- if (length(k) > 4) 10^k[-1] else sort(unique(c(10^k, 3 * 10^k)))
    b <- c(-rev(b), 0, b)
    b[b >= lims[1] & b <= lims[2]]
  }
}

# ggplot2 3.5.0 renamed the scale argument `trans` to `transform`
trans_arg <- if (utils::packageVersion("ggplot2") >= "3.5.0") "transform" else "trans"

# Box median line: 2.5 x the box outline (0.35). ggplot2 4.0.0 replaced
# geom_boxplot(fatten = ) with median.linewidth = (an absolute width).
median_arg <- if (utils::packageVersion("ggplot2") >= "4.0.0") {
  list(median.linewidth = 0.35 * 2.5)
} else {
  list(fatten = 2.5)
}

# Multi-page PDF device that renders "–" and "−". cairo_pdf() is tried first;
# on macOS it needs XQuartz (xquartz.org), so without it the Quartz PDF device
# is used, and elsewhere base pdf() with those characters replaced.
open_pdf <- function(file, width, height) {
  ok <- tryCatch({
    suppressWarnings(cairo_pdf(file, width = width, height = height, onefile = TRUE))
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

# For base pdf() only: replace characters it cannot draw
ascii_dashes <- function(p) {
  fix <- function(x) if (is.character(x)) gsub("\u2212", "-", gsub("\u2013", "-", x)) else x
  p$labels <- lapply(p$labels, fix)
  p
}

# x scale for one figure: transformation, breaks, labels and expansion
make_x_scale <- function(ax) {
  x_trans <- switch(ax$transform,
                    linear     = "identity",
                    log10      = "log10",
                    sqrt       = "sqrt",
                    pseudo_log = if (exists("transform_pseudo_log", envir = asNamespace("scales")))
                      scales::transform_pseudo_log(sigma = ax$sigma, base = 10)   # scales >= 1.3
                    else
                      scales::pseudo_log_trans(sigma = ax$sigma, base = 10)
  )
  x_breaks <- switch(ax$transform,
                     log10      = breaks_log(n = 6),
                     pseudo_log = breaks_pseudo_log(ax$sigma),
                     waiver()
  )
  # Log-type axes span several decades, where label_comma() gives every label
  # the same decimals (0.01, 0.10, 1.00, 10.00); drop trailing zeros instead
  x_labels <- if (ax$transform %in% c("log10", "pseudo_log")) {
    function(x) vapply(x, function(v) if (is.na(v)) NA_character_ else
      format(v, big.mark = ",", scientific = FALSE, drop0trailing = TRUE, trim = TRUE), character(1))
  } else label_comma(accuracy = NULL)
  
  do.call(scale_x_continuous, c(
    list(labels = x_labels,
         breaks = x_breaks,
         expand = expansion(mult = c(0.02, if (label_values) 0.08 else 0.04))),
    setNames(list(x_trans), trans_arg)
  ))
}

scale_note <- function(ax)
  c(linear = "", log10 = " [log scale]", sqrt = " [square-root scale]",
    pseudo_log = " [pseudo-log scale]")[[ax$transform]]
file_sfx <- function(ax) if (ax$transform == "linear") "" else paste0("_", ax$transform)

# Smallest value that can be drawn on the axis: -Inf (no limit) for linear and
# pseudo_log, 0 for sqrt, log_floor (or the automatic floor) for log10
axis_floor <- function(d, ax) {
  if (ax$transform == "sqrt")  return(0)
  if (ax$transform != "log10") return(-Inf)
  if (!is.na(ax$log_floor))    return(ax$log_floor)
  pos <- d$est[is.finite(d$est) & d$est > 0]
  if (length(pos) == 0) pos <- d$hi[is.finite(d$hi) & d$hi > 0]
  if (length(pos) == 0)
    stop("log10 axis: no positive values to plot for ", d$run_id[1], " (", d$panel[1], ").")
  10^(floor(log10(min(pos))) - 1)
}

# Caption note for the axis scale (NULL for linear)
transform_note <- function(x_min, n_clamped, ax) {
  fmt_floor <- format(x_min, scientific = FALSE, drop0trailing = TRUE, trim = TRUE)
  switch(ax$transform,
         log10 = c(
           if (n_clamped > 0)
             paste0("Log scale: values below ", fmt_floor,
                    " (including lower bounds at or below zero) are drawn at ", fmt_floor, ".",
                    if (label_values) " Numbers are the actual medians." else ""),
           if (plot_style == "bars")
             "Points replace bars because a log scale has no zero baseline."
         ),
         sqrt = if (n_clamped > 0)
           "Square-root scale: negative values are drawn at 0.",
         pseudo_log = {
           fmt_sigma <- format(ax$sigma, scientific = FALSE, drop0trailing = TRUE, trim = TRUE)
           sprintf("Pseudo-log scale: linear between −%s and %s, logarithmic beyond.", fmt_sigma, fmt_sigma)
         },
         NULL
  )
}

# =============================================================================
# D. Plot function — one figure (one panel) for one run
# =============================================================================

plot_run <- function(rid, panel_name) {
  
  d <- plot_df |> filter(run_id == rid, panel == panel_name)
  if (nrow(d) == 0) return(NULL)
  fig <- figures[[panel_name]]
  ax  <- axis_settings(fig, rid)
  
  # Drawing positions (*_p): values the axis cannot show are moved to its
  # floor. The unmodified columns are kept for labels, sorting and captions.
  x_min     <- axis_floor(d, ax)
  n_clamped <- sum(c(d$lo, d$q25, d$est, d$q75, d$hi) < x_min, na.rm = TRUE)
  d <- d |>
    mutate(across(c(est, lo, hi, q25, q75), ~ pmax(.x, x_min), .names = "{.col}_p"))
  
  # Source categories keep their fixed order; ports/airports and pairs are
  # sorted by their mean estimate across pollutants, Unknown last. Horizontal
  # bars draw the first factor level at the bottom, so sort ascending to put
  # the largest source at the top.
  d <- d |>
    group_by(scenario) |>
    mutate(mean_est = mean(est, na.rm = TRUE)) |>
    ungroup() |>
    mutate(
      sort_key     = case_when(
        panel == "Source categories" ~ 1e12 - fixed_order,
        scenario == "Unknown"        ~ -Inf,          # residual category: always last
        TRUE                         ~ mean_est
      ),
      scenario_lbl = fct_reorder(droplevels(factor(scenario_lbl)), sort_key, .desc = FALSE)
    )
  
  # Bars and error bars are dodged along y (orientation = "y"). Text cannot be
  # dodged along y in ggplot2 < 4.0, so label positions are computed by hand:
  # row number + the same offsets the bar dodge uses (PM2.5 on top).
  dodge_w <- 0.8
  n_pol   <- nlevels(droplevels(d$pollutant))
  d <- d |>
    mutate(
      row    = as.integer(scenario_lbl),
      pol_i  = n_pol + 1L - as.integer(droplevels(pollutant)),
      y_text = row + (pol_i - (n_pol + 1) / 2) * dodge_w / n_pol
    )
  
  pos <- position_dodge(width = dodge_w, preserve = "single")
  
  # group = reversed pollutant so the dodge draws PM2.5 on top, BC at the bottom
  p <- ggplot(d, aes(y = scenario_lbl, x = est_p, fill = pollutant, group = fct_rev(pollutant))) +
    { if (ax$transform != "log10")   # zero is not on a log axis
      geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.3) } +
    { if (plot_style == "box")
      # summary box plot from the stored percentiles (stat = "identity");
      # whiskers are the 95% UI, not 1.5 x IQR
      do.call(geom_boxplot, c(list(
        aes(xmin = lo_p, xlower = q25_p, xmiddle = est_p, xupper = q75_p, xmax = hi_p,
            group = interaction(fct_rev(pollutant), scenario_lbl),    # one box per group
            colour = pollutant),
        stat = "identity", orientation = "y", position = pos, width = 0.7,
        linewidth = 0.35), median_arg))
      else if (ax$transform == "log10")
        # log axis: points at the median instead of bars (bars need a zero baseline);
        # points use the hand-computed dodge positions, like the labels
        list(
          geom_errorbar(aes(xmin = lo_p, xmax = hi_p), position = pos, orientation = "y",
                        width = 0.25, linewidth = 0.4, colour = "grey20"),
          geom_point(aes(y = y_text, group = NULL), shape = 21, size = 2.6,
                     colour = "grey20", stroke = 0.3)
        )
      else
        list(
          geom_col(position = pos, width = 0.75, orientation = "y"),
          geom_errorbar(aes(xmin = lo_p, xmax = hi_p), position = pos, orientation = "y",
                        width = 0.25, linewidth = 0.4, colour = "grey20")
        ) } +
    { if (label_values)
      geom_text(aes(y = y_text, x = pmax(hi_p, est_p, na.rm = TRUE), label = fmt_value(est), group = NULL),
                hjust = -0.25, size = label_size, colour = "grey20") } +
    scale_fill_manual(values = pollutant_cols, breaks = names(pollutant_cols),
                      labels = pollutant_expr, name = NULL, drop = TRUE) +
    scale_colour_manual(values = pollutant_line, breaks = names(pollutant_line),
                        labels = pollutant_expr, name = NULL, drop = TRUE) +
    make_x_scale(ax) +
    labs(
      title    = sprintf("%s %s", d$otcm_nm[1], fig$title),
      subtitle = sprintf("%s | %s", rid, rates_label(d)),
      x = paste0(str_replace(y_title, "\n", " "), scale_note(ax)), y = NULL,
      caption = paste(c(fig$note, make_caption(d, rid, ax), transform_note(x_min, n_clamped, ax)),
                      collapse = "\n")
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title            = element_text(face = "bold"),
      plot.title.position   = "plot",
      plot.caption.position = "plot",
      plot.subtitle         = element_text(colour = "grey35"),
      plot.caption          = element_text(colour = "grey40", hjust = 0, size = 8),
      panel.grid.major.y    = element_blank(),
      panel.grid.minor      = element_blank(),
      legend.position       = "top",
      plot.background       = element_rect(fill = "white", colour = NA)
    )
  
  attr(p, "fig_height") <- 2.6 + row_height * nlevels(d$scenario_lbl)   # inches
  p
}

# =============================================================================
# E. Build and save — one PNG per run and figure, one PDF per figure
# =============================================================================

for (panel_name in levels(plot_df$panel)) {
  
  fig   <- figures[[panel_name]]
  plots <- set_names(runs) |> map(plot_run, panel_name = panel_name) |> compact()
  if (length(plots) == 0) next
  
  # File suffix per run (overrides may change a run's scale); the PDF gets the
  # shared suffix, or _mixed when the runs in it use different scales
  sfx_run <- map_chr(names(plots), function(rid) file_sfx(axis_settings(fig, rid))) |>
    set_names(names(plots))
  sfx_pdf <- if (n_distinct(sfx_run) == 1) sfx_run[[1]] else "_mixed"
  
  iwalk(plots, function(p, rid) {
    f_png <- file.path(fig_dir, sprintf("burden_bars_%s_%s_%s%s.png", fig$stem, rid, metric, sfx_run[[rid]]))
    ggsave(f_png, p, width = fig$width, height = attr(p, "fig_height"), dpi = 300, bg = "white")
    message("Saved ", f_png)
  })
  
  f_pdf <- file.path(fig_dir, sprintf("burden_bars_%s_%s%s.pdf", fig$stem, metric, sfx_pdf))
  pdf_h <- max(map_dbl(plots, attr, "fig_height"))
  dev_used <- open_pdf(f_pdf, width = fig$width, height = pdf_h)
  walk(plots, function(p) print(if (dev_used == "pdf") ascii_dashes(p) else p))
  dev.off()
  message("Saved ", f_pdf, " (", dev_used, " PDF device)")
}

plot_run(runs[1], "Individual ports and airports")   # show one chart in the viewer
