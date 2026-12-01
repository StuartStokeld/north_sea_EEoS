# Figure 2 (H2, spatial): EEoS deviation and fishing pressure across ICES rectangles (1 deg lon x 0.5 deg lat),
# H2/H3 analysis set (8,938 hauls, 158 rectangles, 1985-2015):
#   A. Map of FP_between (rectangle haul-weighted mean ln(hours + 1), the model's H2 predictor)
#   B. Map of mean |ln B_obs - ln B_pred| (haul-weighted: mean over the rectangle's hauls)
#   C. Rectangle mean |residual| vs FP_between (size = hauls, fill = FP_between) with the pooled FP_between CAR
#      model's fitted line and fixed-effect 95% band; title gives the CAR slope and p
#
# Plotting code adapted from the supervisor's example_scripts 2/code/04_spatial_eeos_deviation_and_fishing_pressure.R
# (copied here; that folder is not tracked). Changes: FP_between in A and C instead of log10 mean hours; the OLS line
# and band in C replaced by the pooled CAR fit (abs_residual ~ FP_between + FP_within * phase_v2 +
# adjacency(1 | stat_rec), REML); the H2/H3 analysis set; ASCII labels with plotmath.
#
# Presentation only: reads pipeline outputs (run_results_stats.R section G); no model is fitted here.
# Run from the repository root:  Rscript pipeline/figures/fig2_spatial.R
# Inputs (RESULTS_STATS_DIR, default outputs/results_stats): G_h2h3_hauls.csv, G_pooled_slopes.csv, G_pooled_lines.csv
# Output (override with FIGURE_OUT_DIR): figures/fig2.png (300 dpi) and fig2.pdf

source(file.path("pipeline", "figures", "R", "fig_style.R"))

# --- 1. Rectangle summary from the H2/H3 analysis set ------------------------------------------------------------
hauls <- read_rs("G_h2h3_hauls.csv")
rect_df <- hauls %>%
  group_by(stat_rec, rect_lon, rect_lat) %>%
  summarise(n_hauls = n(), fp = first(FP_between), eeos_dev = mean(abs_residual), .groups = "drop")
stopifnot(all(tapply(hauls$FP_between, hauls$stat_rec, function(v) diff(range(v))) < 1e-12))

pooled <- read_rs("G_pooled_slopes.csv") %>% filter(term == "FP_between")
line_b <- read_rs("G_pooled_lines.csv") %>% filter(model == "pooled FP_between (H2)")
stats_label <- sprintf("(CAR slope = %+.4f, p = %.3f)", pooled$slope, pooled$p)

lab_fp <- expression(paste("Fishing pressure ", FP[between], " (mean ln(hours + 1))"))
lab_dev <- expression(paste("Mean EEoS deviation |ln(", B[obs], " / ", B[pred], ")|"))
lab_lon <- expression(paste("Longitude (", degree, "E)"))
lab_lat <- expression(paste("Latitude (", degree, "N)"))

# --- 2. Panels A, B and C ------------------------------------------------------------------------------------------
p_A <- ggplot(rect_df, aes(x = rect_lon, y = rect_lat, fill = fp)) +
  geom_tile(width = 1.0, height = 0.5, colour = "grey30", linewidth = 0.15) +
  coord_quickmap() +
  scale_fill_distiller(palette = "RdYlBu", direction = -1, name = lab_fp,
                       guide = guide_colourbar(title.position = "top", title.hjust = 0.5)) +
  labs(title = "A. Mean Fishing Pressure\nby ICES Rectangle", x = lab_lon, y = lab_lat) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")

p_B <- ggplot(rect_df, aes(x = rect_lon, y = rect_lat, fill = eeos_dev)) +
  geom_tile(width = 1.0, height = 0.5, colour = "grey30", linewidth = 0.15) +
  coord_quickmap() +
  scale_fill_distiller(palette = "YlOrRd", direction = 1, name = lab_dev,
                       guide = guide_colourbar(title.position = "top", title.hjust = 0.5)) +
  labs(title = "B. Mean EEoS Deviation\nby ICES Rectangle", x = lab_lon, y = lab_lat) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")

p_C <- ggplot(rect_df, aes(x = fp, y = eeos_dev)) +
  geom_ribbon(data = line_b, aes(x = x, ymin = lo, ymax = hi), inherit.aes = FALSE, fill = "grey60", alpha = 0.4) +
  geom_point(aes(fill = fp, size = n_hauls), shape = 21, colour = "grey25", alpha = 0.85) +
  geom_line(data = line_b, aes(x = x, y = fit), inherit.aes = FALSE, colour = "grey15", linewidth = 0.8) +
  scale_fill_distiller(palette = "RdYlBu", direction = -1, guide = "none") +
  scale_size_continuous(name = "Hauls (n)", range = c(1.2, 4.2)) +
  labs(title = paste0("C. Rectangle Deviation vs. Fishing Pressure\n", stats_label), x = lab_fp, y = lab_dev) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")

# --- 3. Combine panels and save ------------------------------------------------------------------------------------
fig <- (p_A | p_B | p_C) + plot_layout(widths = c(1, 1, 1.35))
ggsave(file.path(out_dir, "fig2.png"), fig, width = 12.5, height = 5.2, dpi = 300)
ggsave(file.path(out_dir, "fig2.pdf"), fig, width = 12.5, height = 5.2)

# --- 4. Print the plotted statistics -------------------------------------------------------------------------------
cat(sprintf("Input:  %s (%s hauls, %d rectangles)\n", rs_dir, format(nrow(hauls), big.mark = ","), nrow(rect_df)))
print_table("A/B/C. Rectangle values (range over rectangles)",
            tibble(quantity = c("FP_between", "mean |residual| (haul-weighted)", "hauls per rectangle"),
                   min = c(min(rect_df$fp), min(rect_df$eeos_dev), min(rect_df$n_hauls)),
                   median = c(median(rect_df$fp), median(rect_df$eeos_dev), median(rect_df$n_hauls)),
                   max = c(max(rect_df$fp), max(rect_df$eeos_dev), max(rect_df$n_hauls))))
print_table("C. Pooled FP_between CAR slope (title)", pooled %>% select(formula, slope, se, z, p, ci_lo, ci_hi))
print_table("C. Pooled CAR fitted line and 95% band (ends and middle)",
            line_b[c(1, 51, nrow(line_b)), c("x", "fit", "lo", "hi")])
cat(sprintf("Saved:  %s/fig2.png, .pdf\n", out_dir))
