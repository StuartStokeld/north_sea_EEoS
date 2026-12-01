# Figure S3 (H3 by phase): rectangle-year mean |ln B_obs - ln B_pred| vs FP_within in each policy phase (one point per
# rectangle-year), with the phase-specific fitted line and fixed-effect 95% band of the primary CAR model. Panels with
# a Bonferroni-significant FP_within slope are tinted.
# Replaces pipeline/run_h3_presentation_re_scatter_by_phase.R, which plotted the signed residual against the CAR fit
# of the absolute residual.
#
# Presentation only: reads pipeline outputs (run_results_stats.R section G; phase_v2_fp_slopes_by_phase.csv); no model
# is fitted here.
#
# Run from the repository root:  Rscript pipeline/figures/figS3_h3_by_phase.R
# Inputs: see pipeline/figures/R/fig_style.R (RESULTS_STATS_DIR, PHASE_SLOPES)
# Output (override with FIGURE_OUT_DIR): figures/figS3.png (300 dpi) and figS3.pdf

source(file.path("pipeline", "figures", "R", "fig_style.R"))

hauls <- read_rs("G_h2h3_hauls.csv")
pts <- hauls %>% group_by(phase = phase_v2, stat_rec, year) %>%
  summarise(hauls = n(), x = first(FP_within), mean_abs_residual = mean(abs_residual), .groups = "drop")
stopifnot(all(hauls %>% group_by(stat_rec, year) %>% summarise(r = diff(range(FP_within)), .groups = "drop") %>%
                pull(r) < 1e-12))
res <- phase_panel_figure(pts, "FP_within", FALSE,
                          expression(paste(FP[within], " (year deviation from the rectangle mean of ln(hours + 1))")),
                          expression(paste("Rectangle-year mean |ln ", B[obs], " - ln ", B[pred], "|")))
save_fig(res$plot, "figS3", 150)
cat(sprintf("Input:  %s (%s hauls, %s rectangle-years)\n", rs_dir, format(nrow(hauls), big.mark = ","),
            format(nrow(pts), big.mark = ",")))
print_phase_panel_stats(res, pts, "rectangle-year")
