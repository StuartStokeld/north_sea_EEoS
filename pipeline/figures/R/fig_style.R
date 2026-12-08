# Shared style and input helpers for the H2/H3 figures (Figures 2, 3, S2, S3). Sourced by the scripts in
# pipeline/figures/; not a figure script itself (the run loop `pipeline/figures/*.R` does not include this folder).
#
# Inputs, all written by the pipeline (no model is fitted here):
#   RESULTS_STATS_DIR (default outputs/results_stats): G_h2h3_hauls.csv, G_pooled_slopes.csv, G_pooled_lines.csv,
#     G_phase_lines.csv, G_hours_by_year.csv (pipeline/run_results_stats.R section G)
#   PHASE_SLOPES (default outputs/phase_v2_fp_slopes_by_phase.csv): primary CAR phase slopes (model wb_car_v2)
#     (pipeline/run_h2h3_phase_v2_reporting.R)

source(file.path("pipeline", "figures", "R", "labels.R"))
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

rs_dir <- Sys.getenv("RESULTS_STATS_DIR", "outputs/results_stats")
slopes_path <- Sys.getenv("PHASE_SLOPES", "outputs/phase_v2_fp_slopes_by_phase.csv")
out_dir <- Sys.getenv("FIGURE_OUT_DIR", "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Style (matches fig1 / figS1 conventions) ----------------------------------------------------------------------
COL_POINT <- "#0072B2"   # data points and data lines
COL_SIG <- "#D55E00"     # Bonferroni-significant phase(s), identical in every figure
COL_SIG_TINT <- "#FBE6DA" # light tint of COL_SIG for significant panels
COL_NS <- "grey35"       # non-significant estimates
COL_REF <- "grey55"      # dashed reference lines
COL_BAND <- "grey95"     # policy-phase bands
FIG_WIDTH_MM <- 180

theme_fig <- theme_classic(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = rel(1)),
        plot.title.position = "plot",
        strip.background = element_blank(), strip.text = element_text(face = "bold"),
        legend.key.size = unit(3.5, "mm"))

PHASES <- tibble(phase = c("1985-1991", "1992-2001", "2002-2007", "2008-2015"),
                 start = c(1985, 1992, 2002, 2008), end = c(1991, 2001, 2007, 2015))

# Alternate phases shaded (2nd and 4th), so the four policy phases read as bands on a year axis
phase_bands <- function() {
  geom_rect(data = PHASES[c(2, 4), ], aes(xmin = start - 0.5, xmax = end + 0.5, ymin = -Inf, ymax = Inf),
            inherit.aes = FALSE, fill = COL_BAND, colour = NA)
}

need <- function(path, producer) {
  if (!file.exists(path)) stop(path, " not found. Run ", producer, " first.", call. = FALSE)
  path
}
read_rs <- function(name) {
  utils::read.csv(need(file.path(rs_dir, name), "pipeline/run_results_stats.R"), stringsAsFactors = FALSE)
}

# Primary CAR phase slopes with Bonferroni p (x4 within each family) and a significance flag
read_phase_slopes <- function() {
  utils::read.csv(need(slopes_path, "pipeline/run_h2h3_phase_v2_reporting.R"), stringsAsFactors = FALSE) %>%
    filter(model_id == "wb_car_v2") %>%
    transmute(component, phase, start = year_start, end = year_end, slope = fp_slope, se = fp_slope_se,
              lo = slope - 1.96 * se, hi = slope + 1.96 * se, p_raw = p_value,
              p_bonf = pmin(1, 4 * p_value), sig = p_bonf < 0.05)
}

fmt_p <- function(p) ifelse(p < 0.001, "< 0.001", sprintf("= %.3f", p))
# plotmath label for a Bonferroni p, e.g. p[bonf] == "0.008" (use with parse = TRUE)
p_bonf_label <- function(p) ifelse(p < 0.001, 'p[bonf]~"< 0.001"', sprintf('p[bonf]~"= %.3f"', p))
fmt_slope <- function(b) sprintf("%+.4f", b)

save_fig <- function(p, name, height_mm) {
  ggsave(file.path(out_dir, paste0(name, ".png")), p, width = FIG_WIDTH_MM, height = height_mm, units = "mm",
         dpi = 300)
  ggsave(file.path(out_dir, paste0(name, ".pdf")), p, width = FIG_WIDTH_MM, height = height_mm, units = "mm")
  cat(sprintf("Saved:  %s/%s.png, .pdf (%d x %d mm)\n", out_dir, name, FIG_WIDTH_MM, height_mm))
}

print_table <- function(title, df, digits = 4) {
  cat("\n--", title, "\n")
  print(as.data.frame(df), digits = digits, row.names = FALSE)
}

# Supplementary phase panels (Figures S2, S3): points = mean |residual| per unit, phase-specific CAR fitted line and
# fixed-effect 95% band (run_results_stats.R G_phase_lines.csv), Bonferroni-significant panels tinted.
phase_panel_figure <- function(pts, pred, size_by_hauls, x_lab, y_lab) {
  lines <- read_rs("G_phase_lines.csv") %>% filter(predictor == pred)
  sl <- read_phase_slopes() %>% filter(component == pred)
  stopifnot(all(abs(tapply(lines$slope_check, lines$phase, `[`, 1)[sl$phase] - sl$slope) < 1e-10))
  sl$label <- sprintf('"slope %s, "~p[bonf]~"%s"', fmt_slope(sl$slope), fmt_p(sl$p_bonf))
  pt_layer <- if (size_by_hauls) {
    geom_point(aes(size = hauls), colour = COL_POINT, alpha = 0.55, stroke = 0)
  } else {
    geom_point(colour = COL_POINT, alpha = 0.35, stroke = 0, size = 0.9)
  }
  p <- ggplot(pts, aes(x, mean_abs_residual)) +
    geom_rect(data = filter(sl, sig), aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf), inherit.aes = FALSE,
              fill = COL_SIG_TINT) +
    pt_layer +
    geom_ribbon(data = lines, aes(x = x, ymin = lo, ymax = hi), inherit.aes = FALSE, fill = "grey40", alpha = 0.3) +
    geom_line(data = lines, aes(x = x, y = fit, colour = phase %in% sl$phase[sl$sig]), inherit.aes = FALSE,
              linewidth = 0.7) +
    geom_text(data = sl, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE, parse = TRUE, hjust = -0.05,
              vjust = 1.4, size = 2.8) +
    facet_wrap(~phase, nrow = 2) +
    scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = COL_SIG), guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0.03, 0.12))) +
    labs(x = x_lab, y = y_lab) +
    theme_fig + theme(panel.border = element_rect(colour = "grey40", fill = NA, linewidth = 0.3))
  if (size_by_hauls) p <- p + scale_size_area(max_size = 3, breaks = c(5, 10, 20), name = "Hauls") +
    theme(legend.position = "bottom")
  list(plot = p, lines = lines, slopes = sl)
}

print_phase_panel_stats <- function(res, pts, unit) {
  print_table(paste0("Points per phase (", unit, ")"),
              pts %>% group_by(phase) %>% summarise(points = n(), hauls = sum(hauls),
                                                    mean_of_means = mean(mean_abs_residual), .groups = "drop"))
  print_table("Phase slopes (wb_car_v2; p_bonf = 4 x p; tinted panel = sig)",
              res$slopes %>% select(phase, slope, se, lo, hi, p_raw, p_bonf, sig))
  print_table("Fitted line ends (fixed effects; other terms at the phase's means)",
              res$lines %>% group_by(phase) %>% slice(c(1, n())) %>% ungroup() %>% select(phase, x, fit, lo, hi))
}
