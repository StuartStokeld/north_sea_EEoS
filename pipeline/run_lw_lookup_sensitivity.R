# Length-weight table sensitivity: the primary run (FishBase 26.06 lookup, v3) against a full re-run with the
# previous lookup (v2, May 2026). Compares H1 metrics and the eight primary CAR phase slopes. Report only.
#
# The v2 run (run-order step "v2-lookup run" in CLAUDE.md / pipeline/README.md / analysis_protocol.md section 4) is the
# H1 + primary-CAR part of the pipeline with the lookup switched and its own output folder. From the repo root:
#   export EEOS_LW_LOOKUP=v2 EEOS_OUTPUT_DIR=outputs/variants/B2_v2
#   Rscript pipeline/build_datras_state_variables.R
#   Rscript pipeline/build_eeos_predictions.R
#   Rscript pipeline/run_h1_harte_baseline.R
#   Rscript pipeline/import_couce_fishing_effort.R
#   Rscript pipeline/build_h2_rectangle_panel.R
#   Rscript --vanilla pipeline/run_h2h3_within_between.R
#   Rscript --vanilla pipeline/run_h2h3_phase_v2_refit.R
#   Rscript --vanilla pipeline/run_h2h3_phase_v2_reporting.R
#   unset EEOS_LW_LOOKUP EEOS_OUTPUT_DIR
# Shared inputs (HL, HH and both lookups) are read from outputs/; everything else is read from and written to
# EEOS_OUTPUT_DIR, so the Couce import must be re-run there too. outputs/variants/ is not tracked in git.
#
# Inputs: haul_eeos_predictions.rds and phase_v2_reporting_model_objects.rds from outputs/ (primary, v3; or
# EEOS_OUTPUT_DIR) and from EEOS_LW_SENS_DIR (default outputs/variants/B2_v2).
# Outputs: outputs/lw_lookup_sensitivity/ h1_metrics.csv, car_slopes.csv, bpred_ratio.csv (B_pred and B_obs v3/v2
# on the common hauls: median, 5th/95th percentile, share_within_5pct = share of hauls with the ratio in 0.95-1.05).
#
# Run from the repo root: Rscript --vanilla pipeline/run_lw_lookup_sensitivity.R
if (dir.exists(".R_libs")) .libPaths(c(normalizePath(".R_libs"), .libPaths()))   # project-local spaMM
suppressPackageStartupMessages({ library(dplyr); library(readr) })
source(file.path("pipeline", "R", "h1_common.R"))

runs <- c(v3 = eeos_output_dir("."), v2 = Sys.getenv("EEOS_LW_SENS_DIR", "outputs/variants/B2_v2"))
need <- c("haul_eeos_predictions.rds", "phase_v2_reporting_model_objects.rds")
if (!all(file.exists(file.path(runs[["v3"]], need))))
  stop("Primary run incomplete in ", runs[["v3"]], ": run the H1 and H2/H3 steps first (CLAUDE.md run order).",
       call. = FALSE)
if (!all(file.exists(file.path(runs[["v2"]], need))))
  stop("The v2-lookup run is missing (", runs[["v2"]], " needs ", paste(need, collapse = " and "), ").\n",
       "It is not tracked in git. Make it with the 'v2-lookup run' step of the run order (CLAUDE.md,\n",
       "pipeline/README.md, analysis_protocol.md section 4; commands also in the header of this script):\n",
       "EEOS_LW_LOOKUP=v2 EEOS_OUTPUT_DIR=outputs/variants/B2_v2, then build_datras_state_variables.R,\n",
       "build_eeos_predictions.R, run_h1_harte_baseline.R, import_couce_fishing_effort.R, build_h2_rectangle_panel.R,\n",
       "run_h2h3_within_between.R, run_h2h3_phase_v2_refit.R, run_h2h3_phase_v2_reporting.R.", call. = FALSE)
out <- file.path("outputs", "lw_lookup_sensitivity")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

pred <- lapply(runs, function(d) readRDS(file.path(d, "haul_eeos_predictions.rds")))
rep <- lapply(runs, function(d) readRDS(file.path(d, "phase_v2_reporting_model_objects.rds")))

h1 <- bind_rows(lapply(names(runs), function(v) {
  p <- pred[[v]]; y <- log(p$B_obs); x <- log(p$B_pred); r <- y - x; st <- sum((y - mean(y))^2)
  tibble(lookup = v, run_dir = runs[[v]], h1_hauls = nrow(p), log_r2_1to1 = 1 - sum(r^2) / st,
         pearson_r = cor(y, x), mean_log_bias = mean(r), bias_removed_r2 = 1 - sum((r - mean(r))^2) / st,
         median_Bpred_over_Bobs = median(p$B_pred / p$B_obs),
         h2h3_hauls = nrow(rep[[v]]$data), h2h3_rectangles = n_distinct(rep[[v]]$data$stat_rec))
}))
write_csv(h1, file.path(out, "h1_metrics.csv"))

slopes <- function(v) as.data.frame(rep[[v]]$slopes) %>% filter(model_id == "wb_car_v2") %>%
  transmute(component, phase, slope = fp_slope, se = fp_slope_se,
            bonferroni_p = pmin(1, 4 * 2 * pnorm(-abs(fp_slope / fp_slope_se))))
car <- inner_join(slopes("v2"), slopes("v3"), by = c("component", "phase"), suffix = c("_v2", "_v3")) %>%
  transmute(component, phase, slope_v2, slope_v3, rel_change = (slope_v3 - slope_v2) / slope_v2,
            bonferroni_p_v2, bonferroni_p_v3, flag_size = abs(rel_change) > 0.2,
            flag_sig = (bonferroni_p_v2 < 0.05) != (bonferroni_p_v3 < 0.05))
write_csv(car, file.path(out, "car_slopes.csv"))

common <- inner_join(pred$v2 %>% select(haul_key, B_pred_v2 = B_pred, B_obs_v2 = B_obs),
                     pred$v3 %>% select(haul_key, B_pred_v3 = B_pred, B_obs_v3 = B_obs), by = "haul_key")
ratio_row <- function(r, q) tibble(quantity = q, hauls = length(r), median = median(r),
                                   p05 = quantile(r, .05, names = FALSE), p95 = quantile(r, .95, names = FALSE),
                                   share_within_5pct = mean(r >= 0.95 & r <= 1.05))
ratio <- bind_rows(ratio_row(common$B_pred_v3 / common$B_pred_v2, "B_pred v3/v2"),
                   ratio_row(common$B_obs_v3 / common$B_obs_v2, "B_obs v3/v2"))
write_csv(ratio, file.path(out, "bpred_ratio.csv"))

options(width = 200)
print(as.data.frame(h1), digits = 4); cat("\n"); print(car, digits = 3); cat("\n"); print(as.data.frame(ratio), digits = 4)
cat(sprintf("\nHauls with B_pred within +/-5%% (v3/v2 in 0.95-1.05): %.1f%% of %d\n", 100 * ratio$share_within_5pct[1], ratio$hauls[1]))
cat("Saved:", out, "\n")
