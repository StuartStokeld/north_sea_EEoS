# Figure 2, version C (H2, spatial): (a) map of FP_between, (b) map of mean |residual|, (c) rectangle mean |residual|
# vs FP_between with the pooled CAR fitted line and 95% band, (d) the four FP_between phase slopes of the primary CAR
# model with 95% CIs (Bonferroni-significant phase in the highlight colour).
#
# Presentation only: reads pipeline outputs (run_results_stats.R section G; phase_v2_fp_slopes_by_phase.csv) and draws
# the figure. All lines, bands and slopes come from the CAR models; no model is fitted here.
#
# Run from the repository root:  Rscript pipeline/figures/fig2c_spatial.R
# Inputs: see pipeline/figures/R/fig_style.R (RESULTS_STATS_DIR, PHASE_SLOPES)
# Output (override with FIGURE_OUT_DIR): figures/fig2c.png (300 dpi) and fig2c.pdf

source(file.path("pipeline", "figures", "R", "fig_style.R"))
source(file.path("pipeline", "figures", "R", "fig2_panels.R"))

fig <- (p_a | p_b) / (p_c | p_d) +
  plot_layout(heights = c(1.45, 1)) +
  plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(face = "bold"))
save_fig(fig, "fig2c", 200)
print_fig2_stats(with_d = TRUE)
