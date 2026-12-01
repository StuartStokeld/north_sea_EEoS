# Figure 3 (H3, temporal): three panels on one shared year axis (1985-2015), policy phases shaded.
#   a  rectangle-year mean |ln B_obs - ln B_pred| by year (boxplots) and the annual haul-weighted mean (line)
#   b  total Couce trawling hours per year over the 158 rectangles of the H2/H3 analysis set
#   c  FP_within phase slopes of the primary CAR model, each a segment over its phase's years with its 95% CI band;
#      Bonferroni-significant phases in the highlight colour; pooled FP_within CAR slope dashed across all years
#
# Presentation only: reads pipeline outputs (run_results_stats.R section G; phase_v2_fp_slopes_by_phase.csv) and draws
# the figure. All slopes and bands come from the CAR models; no model is fitted here.
#
# Run from the repository root:  Rscript pipeline/figures/fig3_temporal.R
# Inputs: see pipeline/figures/R/fig_style.R (RESULTS_STATS_DIR, PHASE_SLOPES)
# Output (override with FIGURE_OUT_DIR): figures/fig3.png (300 dpi) and fig3.pdf

source(file.path("pipeline", "figures", "R", "fig_style.R"))

hauls <- read_rs("G_h2h3_hauls.csv")
rect_year <- hauls %>% group_by(stat_rec, year) %>%
  summarise(hauls = n(), mean_abs_residual = mean(abs_residual), .groups = "drop")
annual <- hauls %>% group_by(year) %>%
  summarise(hauls = n(), rect_years = n_distinct(stat_rec), mean_abs_residual = mean(abs_residual), .groups = "drop")
hours <- read_rs("G_hours_by_year.csv")
slopes_w <- read_phase_slopes() %>% filter(component == "FP_within")
pooled <- read_rs("G_pooled_slopes.csv") %>% filter(term == "FP_within")

yr_scale <- scale_x_continuous(limits = c(1984.5, 2015.5), breaks = seq(1985, 2015, 5), expand = c(0, 0))
no_x <- theme(axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())

# ---- a. Prediction error by year -----------------------------------------------------------------------------------
y_top <- max(rect_year$mean_abs_residual)
p_a <- ggplot(rect_year, aes(year, mean_abs_residual)) +
  phase_bands() +
  geom_boxplot(aes(group = year), fill = "grey97", colour = "grey45", width = 0.7, linewidth = 0.3,
               outlier.size = 0.4, outlier.colour = "grey60") +
  geom_line(data = annual, colour = COL_POINT, linewidth = 0.7) +
  geom_point(data = annual, colour = COL_POINT, size = 1) +
  annotate("text", x = (PHASES$start + PHASES$end) / 2, y = y_top * 1.08, label = PHASES$phase, size = 2.8,
           colour = "grey30") +
  yr_scale + scale_y_continuous(expand = expansion(mult = c(0.02, 0.02))) +
  labs(title = "EEoS prediction error",
       y = expression(paste("Rectangle-year mean |ln ", B[obs], " - ln ", B[pred], "|"))) +
  theme_fig + no_x

# ---- b. Trawling hours ---------------------------------------------------------------------------------------------
p_b <- ggplot(hours, aes(year, hours_total / 1e6)) +
  phase_bands() +
  geom_line(colour = COL_POINT, linewidth = 0.7) + geom_point(colour = COL_POINT, size = 1) +
  yr_scale + scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(title = "Fishing pressure", y = expression(paste("Trawling hours (", 10^6, ")"))) +
  theme_fig + no_x

# ---- c. FP_within phase slopes ---------------------------------------------------------------------------------------
seg <- slopes_w %>% mutate(x0 = start - 0.5, x1 = end + 0.5)
p_c <- ggplot(seg) +
  phase_bands() +
  geom_hline(yintercept = 0, linetype = "dashed", colour = COL_REF) +
  geom_rect(aes(xmin = x0, xmax = x1, ymin = lo, ymax = hi, fill = sig), alpha = 0.3) +
  geom_segment(aes(x = x0, xend = x1, y = slope, yend = slope, colour = sig), linewidth = 1) +
  geom_hline(yintercept = pooled$slope, linetype = "longdash", colour = "black", linewidth = 0.4) +
  annotate("text", x = 2015.3, y = pooled$slope, hjust = 1, vjust = -0.5, size = 2.8,
           label = sprintf("pooled %s (p %s)", fmt_slope(pooled$slope), fmt_p(pooled$p))) +
  geom_text(data = filter(seg, sig), aes(x = (x0 + x1) / 2, y = ifelse(slope > 0, hi, lo),
                                         vjust = ifelse(slope > 0, -0.4, 1.4), label = p_bonf_label(p_bonf)),
            colour = COL_SIG, size = 2.8, parse = TRUE) +
  scale_colour_manual(values = c(`FALSE` = COL_NS, `TRUE` = COL_SIG), guide = "none") +
  scale_fill_manual(values = c(`FALSE` = "grey60", `TRUE` = COL_SIG), guide = "none") +
  yr_scale + scale_y_continuous(expand = expansion(mult = c(0.12, 0.12))) +
  labs(title = "Phase-specific slopes (primary CAR model)", x = "Year",
       y = expression(paste(FP[within], " slope (95% CI)"))) +
  theme_fig

fig <- p_a / p_b / p_c + plot_layout(heights = c(1.3, 0.8, 1)) +
  plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(face = "bold"))
save_fig(fig, "fig3", 200)

# ---- Print the plotted statistics -----------------------------------------------------------------------------------
cat(sprintf("Input:  %s (%s hauls, %s rectangle-years, %d rectangles)\n", rs_dir, format(nrow(hauls), big.mark = ","),
            format(nrow(rect_year), big.mark = ","), n_distinct(hauls$stat_rec)))
print_table("a. Annual haul-weighted mean |residual| and rectangle-year medians",
            annual %>% left_join(rect_year %>% group_by(year) %>%
                                   summarise(rect_year_median = median(mean_abs_residual)), by = "year"))
print_table("b. Total trawling hours per year (158 rectangles)", hours, digits = 7)
print_table("c. FP_within phase slopes (wb_car_v2; p_bonf = 4 x p)",
            slopes_w %>% select(phase, slope, se, lo, hi, p_raw, p_bonf, sig))
print_table("c. Pooled FP_within CAR slope", pooled %>% select(formula, slope, se, z, p, ci_lo, ci_hi))
