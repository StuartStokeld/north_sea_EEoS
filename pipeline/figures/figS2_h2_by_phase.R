# Figure S2 (H2 by phase): rectangle mean |ln B_obs - ln B_pred| vs FP_between in each policy phase (one point per
# rectangle x phase; size = hauls), with the phase-specific fitted line and fixed-effect 95% band of the primary CAR
# model. Panels with a Bonferroni-significant FP_between slope are tinted.
# Replaces pipeline/run_h2_presentation_car_scatter_by_phase.R, which plotted the signed residual against the CAR fit
# of the absolute residual.
#
# Presentation only: reads pipeline outputs (run_results_stats.R section G; phase_v2_fp_slopes_by_phase.csv); no model
# is fitted here.
#
# Run from the repository root:  Rscript pipeline/figures/figS2_h2_by_phase.R
# Inputs: see pipeline/figures/R/fig_style.R (RESULTS_STATS_DIR, PHASE_SLOPES)
# Output (override with FIGURE_OUT_DIR): figures/figS2.png (300 dpi) and figS2.pdf

source(file.path("pipeline", "figures", "R", "fig_style.R"))

hauls <- read_rs("G_h2h3_hauls.csv")
pts <- hauls %>% group_by(phase = phase_v2, stat_rec) %>%
  summarise(hauls = n(), x = first(FP_between), mean_abs_residual = mean(abs_residual), .groups = "drop")
res <- phase_panel_figure(pts, "FP_between", TRUE,
                          expression(paste(FP[between], " (rectangle mean ln(hours + 1))")),
                          expression(paste("Rectangle mean |ln ", B[obs], " - ln ", B[pred], "| in phase")))
save_fig(res$plot, "figS2", 165)
cat(sprintf("Input:  %s (%s hauls, %d rectangles)\n", rs_dir, format(nrow(hauls), big.mark = ","),
            n_distinct(hauls$stat_rec)))
print_phase_panel_stats(res, pts, "rectangle x phase")
