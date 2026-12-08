# Figure 3 (H3, temporal): EEoS deviation and basin fishing pressure over time, H2/H3 analysis set (8,938 hauls,
# 158 rectangles, 1985-2015):
#   A. Rectangle-year mean |ln B_obs - ln B_pred| by year (jitter + boxplots), filled by basin fishing pressure
#   B. Annual haul-weighted mean |residual| and fishing pressure of the typical rectangle (exp(basin_fp) - 1 hours),
#      each as % change from its own 1985-2015 mean, on one axis.
#      Background bands = policy phases, labelled with the FP_within phase slope and Bonferroni p of the primary CAR
#      model; Bonferroni-significant phases tinted
# Basin fishing pressure = mean ln(hours + 1) across the 158 rectangles per year (the model's units; a rectangle-year
# without a Couce record counts as 0 hours).
#
# Plotting code adapted from the supervisor's example_scripts 2/code/03_temporal_eeos_deviation_and_fishing_pressure.R
# (copied here; that folder is not tracked). Changes: ln(hours + 1) over the 158 analysis rectangles instead of log10
# hours over all Couce rectangles; % change from the 1985-2015 mean on one axis instead of a rescaled second axis; phase bands with CAR
# slopes; the H2/H3 analysis set; ASCII labels with plotmath.
#
# Presentation only: reads pipeline outputs; no model is fitted here.
# Run from the repository root:  Rscript pipeline/figures/fig3_temporal.R
# Inputs: RESULTS_STATS_DIR (default outputs/results_stats): G_h2h3_hauls.csv, G_hours_by_year.csv;
#         PHASE_SLOPES (default outputs/phase_v2_fp_slopes_by_phase.csv)
# Output (override with FIGURE_OUT_DIR): figures/fig3.png (300 dpi) and fig3.pdf

source(file.path("pipeline", "figures", "R", "fig_style.R"))

# --- 1. Rectangle-year and basin-year summaries ----------------------------------------------------------------------
hauls <- read_rs("G_h2h3_hauls.csv")
basin_effort <- read_rs("G_hours_by_year.csv") %>% select(year, basin_fp)

rect_year_df <- hauls %>%
  group_by(stat_rec, year) %>%
  summarise(eeos_dev = mean(abs_residual), n_hauls = n(), .groups = "drop") %>%
  inner_join(basin_effort, by = "year")

# Panel B: % change from each series' 1985-2015 mean (mean over the 31 years). Fishing pressure in hours for the
# typical rectangle: exp(mean ln(hours + 1)) - 1, the back-transform of basin_fp.
pct <- function(x) 100 * (x / mean(x) - 1)
basin_year_df <- rect_year_df %>%
  group_by(year, basin_fp) %>%
  summarise(mean_eeos_dev = weighted.mean(eeos_dev, w = n_hauls), hauls = sum(n_hauls), .groups = "drop") %>%
  mutate(typical_hours = exp(basin_fp) - 1, pct_eeos_dev = pct(mean_eeos_dev), pct_hours = pct(typical_hours))
stopifnot(nrow(basin_year_df) == 31L)

# Checks against the G_* inputs: haul-weighted annual mean = mean over the year's hauls; basin_fp as saved
chk <- hauls %>% group_by(year) %>% summarise(direct = mean(abs_residual), n = n(), .groups = "drop") %>%
  inner_join(basin_year_df, by = "year")
stopifnot(max(abs(chk$direct - chk$mean_eeos_dev)) < 1e-12, all(chk$n == chk$hauls),
          max(abs(basin_year_df$basin_fp - read_rs("G_hours_by_year.csv")$basin_fp[match(basin_year_df$year,
                                                                                           read_rs("G_hours_by_year.csv")$year)])) < 1e-12)

# Lighter phase bands than Figures S2/S3: tint at about half the opacity of COL_SIG_TINT, paler grey otherwise
BAND_SIG <- "#FDF3ED"
BAND_NS <- "grey96"

slopes_w <- read_phase_slopes() %>% filter(component == "FP_within") %>%
  mutate(label = sprintf("%+.3f, p = %.3f", slope, p_bonf))

x_scale <- scale_x_continuous(limits = c(1984.4, 2015.6), breaks = seq(1985, 2015, by = 5), expand = c(0.01, 0.01))
lab_basin <- expression(paste("Basin fishing pressure (mean ln(hours + 1))"))

# --- 2. Panels A and B -----------------------------------------------------------------------------------------------
p_A <- ggplot(rect_year_df, aes(x = year, y = eeos_dev, group = year)) +
  geom_jitter(aes(colour = basin_fp), width = 0.2, size = 0.8, alpha = 0.4) +
  geom_boxplot(aes(fill = basin_fp), width = 0.65, outlier.shape = NA, alpha = 0.8) +
  scale_fill_distiller(palette = "RdYlBu", direction = -1, name = lab_basin) +
  scale_colour_distiller(palette = "RdYlBu", direction = -1, guide = "none") +
  x_scale +
  labs(title = "A. Rectangle EEoS Deviation by Year Coloured by Basin Fishing Pressure", x = NULL,
       y = lab_resid("EEoS deviation ")) +
  theme_bw(base_size = 11) +
  theme(legend.position = "top")

y_rng <- range(c(basin_year_df$pct_eeos_dev, basin_year_df$pct_hours))
LEG_DEV <- "Mean EEoS deviation"
LEG_FP <- "Fishing pressure (typical rectangle, hours)"
p_B <- ggplot(basin_year_df, aes(x = year)) +
  geom_rect(data = slopes_w, aes(xmin = start - 0.5, xmax = end + 0.5, ymin = -Inf, ymax = Inf, fill = sig),
            inherit.aes = FALSE) +
  geom_vline(xintercept = slopes_w$start[-1] - 0.5, colour = "white", linewidth = 1.2) +
  geom_text(data = slopes_w, aes(x = (start + end) / 2, y = Inf, label = label), inherit.aes = FALSE,
            vjust = 1.5, size = 3.2) +
  geom_hline(yintercept = 0, colour = "grey55", linetype = "dashed", linewidth = 0.4) +
  geom_line(aes(y = pct_eeos_dev, colour = LEG_DEV), linewidth = 1.0) +
  geom_point(aes(y = pct_eeos_dev, colour = LEG_DEV), size = 2.2) +
  geom_line(aes(y = pct_hours, colour = LEG_FP), linewidth = 1.0, linetype = "dashed") +
  geom_point(aes(y = pct_hours, colour = LEG_FP), size = 2.2, shape = 15) +
  scale_fill_manual(values = c(`TRUE` = BAND_SIG, `FALSE` = BAND_NS), guide = "none") +
  scale_colour_manual(name = NULL, breaks = c(LEG_DEV, LEG_FP),
                      values = setNames(c("firebrick", "steelblue4"), c(LEG_DEV, LEG_FP))) +
  x_scale +
  scale_y_continuous(limits = c(y_rng[1], y_rng[2] + 0.22 * diff(y_rng))) +
  labs(title = "B. Annual Mean EEoS Deviation and Basin Fishing Pressure",
       subtitle = expression(paste("Bands: policy phases, labelled with the ", FP[within],
                                   " slope and Bonferroni p (primary CAR model); significant phases tinted")),
       x = "Year", y = "Change from 1985-2015 mean (%)") +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", panel.grid = element_blank())

# --- 3. Combine panels and save ------------------------------------------------------------------------------------
fig <- p_A / p_B
ggsave(file.path(out_dir, "fig3.png"), fig, width = 10, height = 8.5, dpi = 300)
ggsave(file.path(out_dir, "fig3.pdf"), fig, width = 10, height = 8.5)

# --- 4. Print the plotted statistics -------------------------------------------------------------------------------
cat(sprintf("Input:  %s (%s hauls, %s rectangle-years, %d rectangles)\n", rs_dir, format(nrow(hauls), big.mark = ","),
            format(nrow(rect_year_df), big.mark = ","), n_distinct(hauls$stat_rec)))
print_table("A/B. Annual values: raw and % change from the 1985-2015 mean (typical_hours = exp(basin_fp) - 1)",
            basin_year_df %>% left_join(rect_year_df %>% group_by(year) %>%
                                          summarise(rect_years = n(), median_rect_year_dev = median(eeos_dev)),
                                        by = "year"))
print_table("B. Reference means (1985-2015, 31 years) and range of % change",
            tibble(series = c("mean |residual| (haul-weighted)", "typical rectangle hours"),
                   mean_1985_2015 = c(mean(basin_year_df$mean_eeos_dev), mean(basin_year_df$typical_hours)),
                   pct_min = c(min(basin_year_df$pct_eeos_dev), min(basin_year_df$pct_hours)),
                   pct_max = c(max(basin_year_df$pct_eeos_dev), max(basin_year_df$pct_hours))))
cat("Checks passed: annual mean = mean over the year's hauls (G_h2h3_hauls.csv); basin_fp = G_hours_by_year.csv\n")
print_table("B. Band labels: FP_within phase slopes (wb_car_v2; p_bonf = 4 x p)",
            slopes_w %>% select(phase, slope, se, p_raw, p_bonf, sig, label))
cat(sprintf("Saved:  %s/fig3.png, .pdf\n", out_dir))
