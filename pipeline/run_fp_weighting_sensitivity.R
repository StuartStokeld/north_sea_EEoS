# FP_between weighting sensitivity (Table S6; report only, changes no pipeline output).
#   Primary:        FP_between = mean of ln(hours+1) over the rectangle's HAULS (years with more hauls weigh more);
#                   this haul weighting is what makes FP_within average exactly zero within each rectangle.
#   Year-weighted:  FP_between = mean of ln(hours+1) over the rectangle's DISTINCT survey years (each year once);
#                   FP_within  = haul value - that mean.
# Refits the primary shared CAR model (same data, adjacency, formula, REML) with the year-weighted terms, and checks
# that refitting the haul-weighted data reproduces the stored primary slopes.
#
# Input: phase_v2_reporting_model_objects.rds from eeos_output_dir() (EEOS_OUTPUT_DIR; unset = outputs/).
# Outputs: <eeos_output_dir()>/fp_weighting_sensitivity/ summary_correlations.csv, rectangle_fp_between_hw_vs_yw.csv,
#   car_slopes_hw_vs_yw.csv, car_fit_yw.csv.
#
# Run from the repo root after run_h2h3_phase_v2_reporting.R: Rscript --vanilla pipeline/run_fp_weighting_sensitivity.R
if (dir.exists(".R_libs")) .libPaths(c(normalizePath(".R_libs"), .libPaths()))   # project-local spaMM
suppressPackageStartupMessages({ library(dplyr); library(readr) })
source(file.path("pipeline", "R", "h1_common.R"))
source(file.path("pipeline", "R", "h2h3_within_between_helpers.R"))
in_dir <- eeos_output_dir(".")
out <- file.path(in_dir, "fp_weighting_sensitivity")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

rep_obj <- readRDS(file.path(in_dir, "phase_v2_reporting_model_objects.rds"))
d <- as.data.frame(rep_obj$data)
adj <- rep_obj$adjMatrix

# log_hours_total must be one value per rectangle-year for "each year once" to be well defined
ry_n <- d %>% group_by(stat_rec, year) %>% summarise(k = n_distinct(log_hours_total), .groups = "drop")
stopifnot(all(ry_n$k == 1))
# the stored FP_between is the haul-weighted mean on this same data
chk <- d %>% group_by(stat_rec) %>% summarise(hw = mean(log_hours_total), stored = first(FP_between), .groups = "drop")
stopifnot(max(abs(chk$hw - chk$stored)) < 1e-10)

yw <- d %>% distinct(stat_rec, year, log_hours_total) %>% group_by(stat_rec) %>%
  summarise(FP_between_yw = mean(log_hours_total), n_years = n(), .groups = "drop")
rect <- d %>% group_by(stat_rec) %>%
  summarise(FP_between_hw = first(FP_between), n_hauls = n(), .groups = "drop") %>%
  inner_join(yw, by = "stat_rec") %>%
  mutate(diff_yw_minus_hw = FP_between_yw - FP_between_hw) %>% arrange(desc(abs(diff_yw_minus_hw)))
write_csv(rect, file.path(out, "rectangle_fp_between_hw_vs_yw.csv"))

d_yw <- d %>% left_join(yw %>% select(stat_rec, FP_between_yw), by = "stat_rec") %>%
  mutate(FP_between = FP_between_yw, FP_within = log_hours_total - FP_between_yw)

# (1) and (2)
s12 <- tibble(
  n_rectangles = nrow(rect),
  cor_hw_yw_pearson = cor(rect$FP_between_hw, rect$FP_between_yw),
  cor_hw_yw_spearman = cor(rect$FP_between_hw, rect$FP_between_yw, method = "spearman"),
  max_abs_diff = max(abs(rect$diff_yw_minus_hw)),
  max_abs_diff_rect = rect$stat_rec[1],
  median_abs_diff = median(abs(rect$diff_yw_minus_hw)),
  sd_FP_between_hw = sd(rect$FP_between_hw),
  cor_between_within_hw_hauls = cor(d$FP_between, d$FP_within),
  cor_between_within_yw_hauls = cor(d_yw$FP_between, d_yw$FP_within),
  max_abs_rect_mean_FP_within_yw = max(abs(tapply(d_yw$FP_within, d_yw$stat_rec, mean)))
)
write_csv(s12, file.path(out, "summary_correlations.csv"))

# (3) refit the primary CAR with year-weighted terms
fit_car <- function(dd) {
  dd$stat_rec <- factor(as.character(dd$stat_rec), levels = rownames(adj))
  spaMM::fitme(abs_residual ~ FP_between * phase_v2 + FP_within * phase_v2 + adjacency(1 | stat_rec),
               data = dd, adjMatrix = adj, method = "REML")
}
ph <- levels(d$phase_v2)
slopes <- function(fit, lab) bind_rows(
  extract_wb_phase_slopes_spamm(fit, "FP_between", "car", "H2", phases = ph),
  extract_wb_phase_slopes_spamm(fit, "FP_within", "car", "H3", phases = ph)
) %>% transmute(version = lab, component, phase, slope = fp_slope, se = fp_slope_se, z = statistic,
                p_raw = p_value, p_bonf = pmin(1, 4 * p_value))
fit_yw <- fit_car(d_yw)
s_hw <- slopes(rep_obj$fit_wb_car_v2, "haul_weighted")
s_yw <- slopes(fit_yw, "year_weighted")
# guard: the stored primary fit reproduces when refitted
s_hw_refit <- slopes(fit_car(d), "haul_weighted_refit")
stopifnot(max(abs(s_hw_refit$slope - s_hw$slope)) < 1e-6)

cmp <- s_hw %>% select(component, phase, slope_hw = slope, se_hw = se, p_bonf_hw = p_bonf) %>%
  inner_join(s_yw %>% select(component, phase, slope_yw = slope, se_yw = se, p_raw_yw = p_raw, p_bonf_yw = p_bonf),
             by = c("component", "phase")) %>%
  mutate(sign_change = sign(slope_hw) != sign(slope_yw),
         bonf_sig_hw = p_bonf_hw < 0.05, bonf_sig_yw = p_bonf_yw < 0.05,
         bonf_change = bonf_sig_hw != bonf_sig_yw,
         pct_change_slope = 100 * (slope_yw - slope_hw) / abs(slope_hw))
write_csv(cmp, file.path(out, "car_slopes_hw_vs_yw.csv"))
rp <- spaMM::get_ranPars(fit_yw)
write_csv(tibble(rho_yw = rp$corrPars[[1]]$rho, lambda_yw = unname(rp$lambda), phi_yw = rp$phi,
                 logLik_yw = as.numeric(stats::logLik(fit_yw)),
                 logLik_hw = as.numeric(stats::logLik(rep_obj$fit_wb_car_v2))),
          file.path(out, "car_fit_yw.csv"))
print(as.data.frame(s12)); print(head(rect, 8)); print(as.data.frame(cmp), digits = 3)
print(read_csv(file.path(out, "car_fit_yw.csv"), show_col_types = FALSE))
