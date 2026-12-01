# Figure 1: predicted vs observed haul log-biomass (1985-2015)
#   A. EEoS prediction:   ln(B_pred)
#   B. Metabolism alone:  ln(E * m_min)
#   C. Sample mean:       mean(ln(B_obs))
#
# Presentation only: reads the output of pipeline/build_eeos_predictions.R and
# draws the figure. No analysis is done here. Ported from the supervisor's
# example_scripts 2/code/02_eeos_biomass_predictions.R; the plotting is
# unchanged except for the panel statistics:
#   R^2  = 1:1 log R^2, 1 - SS_res / SS_tot (as log_r2() in the pipeline)
#   r^2  = Pearson r^2 (0 for panel C, where the prediction is constant)
#   Bias = mean(ln B_obs - ln B_pred) (negative = over-prediction)
#
# Run from the repository root:
#   Rscript pipeline/figures/fig1_eeos_biomass_predictions.R
#
# Input  (override with EEOS_PREDICTIONS):  outputs/haul_eeos_predictions.rds
#   per-haul B_obs, ln_B_pred, E (normalised) and m_min
# Output (override with FIGURE_OUT_DIR):    figures/
#   fig1.png (300 dpi) and fig1.pdf

source(file.path("pipeline", "figures", "R", "labels.R"))   # shared plotmath labels
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

in_path <- Sys.getenv("EEOS_PREDICTIONS", "outputs/haul_eeos_predictions.rds")
out_dir <- Sys.getenv("FIGURE_OUT_DIR", "figures")
if (!file.exists(in_path)) stop(in_path, " not found. Run pipeline/build_eeos_predictions.R first.")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- 1. Load haul data ---------------------------------------------------------
hauls <- readRDS(in_path) %>%
  mutate(
    ln_B_obs   = log(B_obs),
    ln_B_eeos  = ln_B_pred,
    ln_B_metab = log(E * m_min),
    ln_B_mean  = mean(log(B_obs), na.rm = TRUE)
  )

# 1:1 R^2, Pearson r^2 and bias for one panel.
calc_stats <- function(pred, obs) {
  list(
    r2_1to1 = 1 - sum((obs - pred)^2) / sum((obs - mean(obs))^2),
    r2      = if (sd(pred) == 0) 0 else cor(obs, pred)^2,
    bias    = mean(obs - pred)
  )
}

# Plotmath subtitle; numbers are quoted strings so the formatting is kept.
stats_label <- function(s) {
  bias_str <- if (abs(s$bias) < 0.005) "0.00" else sprintf("%+.2f", s$bias)
  bquote(paste("(", R^2, " = ", .(sprintf("%.2f", s$r2_1to1)), ", ",
               r^2, " = ", .(sprintf("%.2f", s$r2)), ", Bias = ", .(bias_str), ")"))
}

st <- list(
  eeos  = calc_stats(hauls$ln_B_eeos,  hauls$ln_B_obs),
  metab = calc_stats(hauls$ln_B_metab, hauls$ln_B_obs),
  mean  = calc_stats(hauls$ln_B_mean,  hauls$ln_B_obs)
)

axis_lims <- range(c(hauls$ln_B_obs, hauls$ln_B_eeos, hauls$ln_B_metab), na.rm = TRUE)

# The original two-line title, split into title + subtitle (same size) so the
# statistics line can use plotmath.
panel_theme <- theme_bw(base_size = 11) +
  theme(plot.subtitle = element_text(size = rel(1.2)))

# ---- 2. Build panels A, B and C -----------------------------------------------
p_A <- ggplot(hauls, aes(x = ln_B_obs, y = ln_B_eeos)) +
  geom_point(alpha = 0.08, size = 0.6, colour = "firebrick") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey20", linewidth = 0.7) +
  coord_fixed(xlim = axis_lims, ylim = axis_lims) +
  labs(
    title    = "A. EEoS Prediction",
    subtitle = stats_label(st$eeos),
    x = lab_ln_obs("Observed Biomass "),
    y = lab_ln_pred("Predicted Biomass ")
  ) +
  panel_theme

p_B <- ggplot(hauls, aes(x = ln_B_obs, y = ln_B_metab)) +
  geom_point(alpha = 0.08, size = 0.6, colour = "steelblue4") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey20", linewidth = 0.7) +
  coord_fixed(xlim = axis_lims, ylim = axis_lims) +
  labs(
    title    = "B. Metabolism Alone",
    subtitle = stats_label(st$metab),
    x = lab_ln_obs("Observed Biomass "),
    y = expression("Predicted Biomass ln(" * E %*% m[min] * ")")
  ) +
  panel_theme

p_C <- ggplot(hauls, aes(x = ln_B_obs, y = ln_B_mean)) +
  geom_point(alpha = 0.08, size = 0.6, colour = "grey35") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey20", linewidth = 0.7) +
  coord_fixed(xlim = axis_lims, ylim = axis_lims) +
  labs(
    title    = "C. Mean Biomass",
    subtitle = stats_label(st$mean),
    x = lab_ln_obs("Observed Biomass "),
    y = expression("Predicted Biomass mean(ln " * B[obs] * ")")
  ) +
  panel_theme

# ---- 3. Combine panels and save -----------------------------------------------
fig <- p_A | p_B | p_C

out_png <- file.path(out_dir, "fig1.png")
out_pdf <- file.path(out_dir, "fig1.pdf")
ggsave(out_png, fig, width = 12, height = 4.5, dpi = 300)
ggsave(out_pdf, fig, width = 12, height = 4.5)

# ---- 4. Print the plotted statistics ------------------------------------------
cat(sprintf("Input:  %s (%s hauls)\n", in_path, format(nrow(hauls), big.mark = ",")))
cat(sprintf("%-18s %8s %8s %8s\n", "Panel", "1:1 R2", "r2", "Bias"))
for (k in names(st)) {
  lab <- c(eeos = "A. EEoS", metab = "B. Metabolism", mean = "C. Mean")[[k]]
  cat(sprintf("%-18s %8.3f %8.3f %+8.3f\n", lab, st[[k]]$r2_1to1, st[[k]]$r2, st[[k]]$bias))
}
cat(sprintf("Saved:  %s\n", out_dir))
