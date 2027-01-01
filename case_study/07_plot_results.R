#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

HERE <- tryCatch({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)])
  f <- gsub("~+~", " ", f, fixed = TRUE)
  if (length(f)) dirname(normalizePath(f)) else getwd()
}, error = function(e) getwd())
OUT_DIR <- Sys.getenv("GCE_CASE_OUTPUT", file.path(HERE, "output"))

selected <- c("consumption", "non-durable", "assets", "housing", "income", "earnings")
pretty <- c(consumption = "Consumption", `non-durable` = "Non-durable",
            assets = "Assets", housing = "Housing", income = "Income",
            earnings = "Earnings")

# Difference in means is IPTW run on an identity adjacency, so that a village's
# interference neighbourhood is itself and its cluster neighbourhood is its own
# sublocation. Computed by 03_run_comparison.R; on the eligible sample the point
# estimates reproduce the difference-in-means column of Leung (2025) exactly.
# Produce both the original figure and a seven-series version. The CRN export
# contains all four methods from the same run, including network-free DIM.
series_colours <- c("DIM (network-free)" = "#C44E7D",
                    "IPTW, 1 km" = "#7A5195", "IPTW, 2 km" = "#D98E04",
                    "CRN, 1 km" = "#34454F", "CRN, 2 km" = "#D54D27",
                    "MRN, 1 km" = "#005F9E", "MRN, 2 km" = "#008B72")

# Major gridlines at "pretty" values for the panel's own range, with one minor
# gridline halfway between consecutive majors.
grid_for <- function(xl) {
  major <- scales::breaks_pretty(n = 6)(xl)
  step <- diff(major)[1]
  minor <- setdiff(seq(min(major) - step, max(major) + step, by = step / 2), major)
  list(major = major, minor = minor)
}

draw_comparison <- function(res, dim_res, output, include_crn = FALSE) {
  cols <- if (include_crn) series_colours else series_colours[!startsWith(names(series_colours), "CRN")]
  series_levels <- names(cols)
  labels <- sub(",", "", series_levels)
  labels[1] <- if (include_crn) "DIM" else "Difference-in-means"
  count <- length(series_levels)
  STEP <- 0.2
  GAP_RATIO <- 2.2
  FIG_HEIGHT <- if (include_crn) 7.1 else 5.6
  res <- res[outcome_label %in% selected & r_n %in% c(1,2)]
  dim_res <- dim_res[outcome_label %in% selected]
  res[, series := paste0(toupper(method), ", ", r_n, " km")]

  # The three eligible-household panels share one horizontal scale, so that the
  # direct, indirect, and total effects remain comparable; it covers every
  # interval, IPTW included, so nothing is truncated there. The non-eligible
  # panel has its own scale, set by all intervals except IPTW, because its
  # intervals are several times wider; one very wide IPTW interval is truncated.
  iv <- function(d) c(d$estimate - 1.96 * d$se, d$estimate + 1.96 * d$se)
  pad <- function(r, f) r + c(-1, 1) * f * diff(r)
  eff3 <- c("Direct", "Indirect", "Total")
  XLIM_ELIG <- pad(range(c(iv(res[sample == "eligible" & effect %in% eff3]),
                           iv(dim_res[sample == "eligible" & effect %in% eff3])),
                         na.rm = TRUE), 0.04)
  XLIM_NON <- pad(range(c(iv(res[sample == "nonelig" & effect == "Total" & method != "iptw"]),
                          iv(dim_res[sample == "nonelig" & effect == "Total"])),
                        na.rm = TRUE), 0.06)

  make_panel <- function(sample_value, effect_value, title, XLIM, show_y = TRUE) {
    G <- grid_for(XLIM)
    d <- copy(res[sample == sample_value & effect == effect_value])
    z <- dim_res[sample == sample_value & effect == effect_value,
                 .(outcome_label, estimate, se)]
    z[, `:=`(sample = sample_value, effect = effect_value, method = "dim",
             r_n = NA_real_, series = "DIM (network-free)")]
    d <- rbindlist(list(d, z), use.names = TRUE, fill = TRUE)
    d[, outcome := factor(pretty[outcome_label], levels = rev(unname(pretty[selected])))]
    d[, series := factor(series, levels = series_levels)]
    if (anyNA(d$series) || any(table(d$outcome, d$series) != 1L) ||
        !all(is.finite(d$estimate) & is.finite(d$se))) {
      stop("Expected one valid estimate for each outcome, method and radius. Run run_all.R with GCE_RADII=1,2.")
    }
    d[, emphasis := factor(ifelse(method == "mrn", "MRN", "Reference"),
                           levels = c("Reference", "MRN"))]
    outcome_spacing <- (count - 1 + GAP_RATIO) * STEP
    offsets <- setNames(((count + 1) / 2 - seq_len(count)) * STEP, series_levels)
    d[, ypos := as.numeric(outcome) * outcome_spacing +
                  offsets[as.character(series)]]
    d[, `:=`(lo = estimate - 1.96 * se, hi = estimate + 1.96 * se)]
    # Intervals are clamped to the shared axis; a clipped end gets an arrowhead.
    d[, `:=`(lo_c = pmax(lo, XLIM[1]), hi_c = pmin(hi, XLIM[2]))]
    clip_hi <- d[hi > XLIM[2]]
    clip_lo <- d[lo < XLIM[1]]
    arrow_len <- 0.035 * diff(XLIM)
    y_breaks <- seq_along(levels(d$outcome)) * outcome_spacing
    # Light bands behind alternate outcomes help the eye group the estimates.
    bands <- data.table(k = seq(1, length(y_breaks), by = 2))
    bands[, `:=`(ymin = k * outcome_spacing - outcome_spacing / 2,
                 ymax = k * outcome_spacing + outcome_spacing / 2)]

    ggplot(d) +
      geom_rect(data = bands, aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax),
                fill = "#F3F4F6", colour = NA, inherit.aes = FALSE) +
      # Vertical grid drawn above the bands so it stays visible in shaded rows.
      geom_vline(xintercept = G$minor,
                 colour = "#E6E8EB", linewidth = 0.3) +
      geom_vline(xintercept = setdiff(G$major, 0),
                 colour = "#D2D6DB", linewidth = 0.4) +
      geom_vline(xintercept = 0, colour = "#8A9099", linewidth = 0.42,
                 linetype = "22") +
      geom_segment(aes(x = lo_c, xend = hi_c, y = ypos, yend = ypos,
                       colour = series, linewidth = emphasis, alpha = emphasis),
                   lineend = "round", show.legend = FALSE, na.rm = TRUE) +
      geom_segment(data = clip_hi,
                   aes(x = hi_c - arrow_len, xend = hi_c, y = ypos, yend = ypos,
                       colour = series),
                   arrow = arrow(length = unit(3.2, "pt"), type = "closed"),
                   linewidth = 0.45, show.legend = FALSE, na.rm = TRUE) +
      geom_segment(data = clip_lo,
                   aes(x = lo_c + arrow_len, xend = lo_c, y = ypos, yend = ypos,
                       colour = series),
                   arrow = arrow(length = unit(3.2, "pt"), type = "closed"),
                   linewidth = 0.45, show.legend = FALSE, na.rm = TRUE) +
      geom_point(aes(x = estimate, y = ypos, colour = series, shape = series,
                     size = emphasis, alpha = emphasis), stroke = 0.75,
                 na.rm = TRUE) +
      scale_y_continuous(breaks = y_breaks,
                         labels = levels(d$outcome),
                         expand = expansion(add = outcome_spacing / 2)) +
      scale_x_continuous(breaks = G$major) +
      coord_cartesian(xlim = XLIM) +
      scale_colour_manual(values = cols, breaks = series_levels, labels = labels, drop = FALSE) +
      scale_shape_manual(values = rep(18, count), drop = FALSE, guide = "none") +
      scale_linewidth_manual(values = c("Reference" = 0.45, "MRN" = 0.78),
                             guide = "none") +
      scale_size_manual(values = c("Reference" = 1.45, "MRN" = 1.8),
                        guide = "none") +
      scale_alpha_manual(values = c("Reference" = 0.82, "MRN" = 1),
                         guide = "none") +
      labs(title = title, x = NULL, y = NULL,
           colour = NULL, shape = NULL) +
      guides(colour = guide_legend(nrow = 1, byrow = TRUE,
               override.aes = list(shape = rep(18, count),
                                   size = rep(2.2, count),
                                   alpha = 1))) +
      theme_minimal(base_family = "Helvetica", base_size = 11.5) +
      theme(panel.grid = element_blank(),
            plot.title = element_text(face = "plain", size = 10.6,
                                      colour = "#343A40", hjust = 0,
                                      margin = margin(b = 3)),
            axis.text.x = element_text(size = 9.5, colour = "#5B616A"),
            axis.text.y = element_text(size = 10, colour = "#2F343B",
                                       margin = margin(r = 5)),
            legend.position = "bottom", legend.text = element_text(size = if (include_crn) 9.6 else 10.5),
            legend.key.width = unit(0.55, "lines"),
            legend.spacing.x = unit(2, "pt"),
            plot.margin = margin(5, 10, 5, 5)) +
      # All panels list the same outcomes in the same order, so only the left
      # column carries outcome labels.
      (if (show_y) theme() else theme(axis.text.y = element_blank()))
  }

  p <- (make_panel("eligible", "Direct", "Eligible: direct effect", XLIM_ELIG) |
        make_panel("eligible", "Indirect", "Eligible: indirect effect", XLIM_ELIG,
                   show_y = FALSE)) /
       (make_panel("eligible", "Total", "Eligible: total effect", XLIM_ELIG) |
        make_panel("nonelig", "Total", "Non-eligible: total effect", XLIM_NON,
                   show_y = FALSE)) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom", legend.title = element_blank(),
          legend.box.spacing = unit(3, "pt"),
          plot.margin = margin(6, 12, 8, 12))

  ggsave(paste0(output, ".png"), p,
         width = 7.2, height = FIG_HEIGHT, dpi = 320, bg = "white")
  ggsave(paste0(output, ".pdf"), p,
         width = 7.2, height = FIG_HEIGHT, device = "pdf", bg = "white")
  message("Wrote ", output, ".{png,pdf}")
}

res <- fread(file.path(OUT_DIR, "results_all.csv"))
dim_res <- fread(file.path(OUT_DIR, "results_dim.csv"))
draw_comparison(res[method %in% c("iptw", "mrn")], dim_res,
                file.path(OUT_DIR, "figure_case_study_comparison"))

folder <- file.path(OUT_DIR, "crn")
if (file.exists(file.path(folder, "comparison.csv"))) {
  all_methods <- fread(file.path(folder, "comparison.csv"))
  draw_comparison(all_methods[method != "dim"], all_methods[method == "dim"],
                  file.path(folder, "figure_case_study_comparison_crn"), TRUE)
  tab <- all_methods[outcome_label %in% selected & method != "dim" & r_n %in% c(1, 2)]
  wide <- dcast(tab, sample + effect + outcome_label + r_n ~ method, value.var = c("estimate", "se"))
  wide[, `:=`(crn_over_mrn = se_crn / se_mrn, crn_over_iptw = se_crn / se_iptw)]
  fwrite(wide, file.path(folder, "network_estimates_48.csv"))
} else {
  message("Run run_all.R to also generate the CRN comparison.")
}
