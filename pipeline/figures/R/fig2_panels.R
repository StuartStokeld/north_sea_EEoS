# Figure 2 panels (H2, spatial), shared by fig2a_spatial.R (panels a-c) and fig2c_spatial.R (panels a-d).
#   a  FP_between per ICES rectangle (the model's predictor: rectangle mean of ln(hours + 1))
#   b  mean |ln B_obs - ln B_pred| per rectangle (haul-weighted: mean over the rectangle's hauls)
#   c  rectangle mean |residual| vs FP_between; point size = hauls; pooled CAR fitted line and fixed-effect 95% band
#   d  the four FP_between phase slopes of the primary CAR model with 95% CIs (version C only)
# Sourced after fig_style.R. Prints every statistic it plots.

hauls <- read_rs("G_h2h3_hauls.csv")
rect <- hauls %>%
  group_by(stat_rec, rect_lon, rect_lat) %>%
  summarise(hauls = n(), FP_between = first(FP_between), mean_abs_residual = mean(abs_residual), .groups = "drop")
stopifnot(all(abs(tapply(hauls$FP_between, hauls$stat_rec, function(v) diff(range(v)))) < 1e-12))
pooled <- read_rs("G_pooled_slopes.csv") %>% filter(term == "FP_between")
line_b <- read_rs("G_pooled_lines.csv") %>% filter(model == "pooled FP_between (H2)")
slopes_b <- read_phase_slopes() %>% filter(component == "FP_between")

# ---- Maps (a, b) -------------------------------------------------------------------------------------------------
# Coastline: Natural Earth 1:50m (rnaturalearth + rnaturalearthdata, both in renv.lock; no download)
land <- rnaturalearth::ne_countries(scale = 50, returnclass = "sf")
xlim <- range(rect$rect_lon) + c(-0.5, 0.5)
ylim <- range(rect$rect_lat) + c(-0.25, 0.25)

map_panel <- function(var, palette, title, fill_lab) {
  ggplot() +
    geom_tile(data = rect, aes(x = rect_lon, y = rect_lat, fill = .data[[var]]),
              width = 1, height = 0.5, colour = "white", linewidth = 0.15) +
    geom_sf(data = land, fill = "grey85", colour = "grey55", linewidth = 0.2) +
    scale_fill_distiller(palette = palette, direction = 1, name = fill_lab) +
    coord_sf(xlim = xlim, ylim = ylim, expand = FALSE, crs = 4326, default_crs = 4326) +
    scale_x_continuous(breaks = seq(-4, 10, 4)) +
    labs(title = title, x = NULL, y = NULL) +
    theme_fig +
    theme(legend.position = "bottom", legend.key.width = unit(10, "mm"), legend.title.position = "top",
          panel.border = element_rect(colour = "grey40", fill = NA, linewidth = 0.3))
}
p_a <- map_panel("FP_between", "Purples", "Fishing pressure",
                 expression(paste(FP[between], " (mean ln(hours + 1))")))
p_b <- map_panel("mean_abs_residual", "Greens", "EEoS prediction error",
                 expression(paste("Mean |ln ", B[obs], " - ln ", B[pred], "|")))

# ---- Scatter with pooled CAR line (c) -----------------------------------------------------------------------------
lab_c <- sprintf("Pooled CAR slope %s (SE %.4f), p %s", fmt_slope(pooled$slope), pooled$se, fmt_p(pooled$p))
p_c <- ggplot(rect, aes(FP_between, mean_abs_residual)) +
  geom_ribbon(data = line_b, aes(x = x, ymin = lo, ymax = hi), inherit.aes = FALSE, fill = "grey75", alpha = 0.6) +
  geom_point(aes(size = hauls), colour = COL_POINT, alpha = 0.55, stroke = 0) +
  geom_line(data = line_b, aes(x = x, y = fit), inherit.aes = FALSE, colour = "black", linewidth = 0.6) +
  scale_size_area(max_size = 3.5, breaks = c(25, 50, 100), name = "Hauls") +
  labs(title = "Prediction error vs fishing pressure", subtitle = lab_c,
       x = expression(paste(FP[between], " (rectangle mean ln(hours + 1))")),
       y = expression(paste("Rectangle mean |ln ", B[obs], " - ln ", B[pred], "|"))) +
  theme_fig + theme(legend.position = "bottom", plot.subtitle = element_text(size = rel(0.85)))

# ---- Phase slopes (d) ----------------------------------------------------------------------------------------------
p_d <- ggplot(slopes_b, aes(phase, slope, colour = sig)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = COL_REF) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15, linewidth = 0.5) +
  geom_point(size = 2) +
  geom_text(data = filter(slopes_b, sig), aes(y = hi, label = p_bonf_label(p_bonf)),
            vjust = -0.5, size = 3, parse = TRUE, show.legend = FALSE) +
  scale_colour_manual(values = c(`FALSE` = COL_NS, `TRUE` = COL_SIG), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  labs(title = "Phase-specific slopes (primary CAR model)", x = "Policy phase",
       y = expression(paste(FP[between], " slope (95% CI)"))) +
  theme_fig

# ---- Print the plotted statistics ----------------------------------------------------------------------------------
print_fig2_stats <- function(with_d) {
  cat(sprintf("Input:  %s (%s hauls, %d rectangles)\n", rs_dir, format(nrow(hauls), big.mark = ","), nrow(rect)))
  print_table("a/b. Rectangle FP_between and haul-weighted mean |residual| (range over rectangles)",
              tibble(quantity = c("FP_between", "mean |residual|", "hauls per rectangle"),
                     min = c(min(rect$FP_between), min(rect$mean_abs_residual), min(rect$hauls)),
                     median = c(median(rect$FP_between), median(rect$mean_abs_residual), median(rect$hauls)),
                     max = c(max(rect$FP_between), max(rect$mean_abs_residual), max(rect$hauls))))
  print_table("c. Pooled FP_between CAR slope", pooled %>% select(formula, slope, se, z, p, ci_lo, ci_hi))
  print_table("c. Pooled CAR fitted line (ends and middle)", line_b[c(1, 51, nrow(line_b)), c("x", "fit", "lo", "hi")])
  if (with_d) print_table("d. FP_between phase slopes (wb_car_v2; p_bonf = 4 x p)",
                          slopes_b %>% select(phase, slope, se, lo, hi, p_raw, p_bonf, sig))
}
