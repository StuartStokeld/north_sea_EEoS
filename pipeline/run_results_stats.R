# Results statistics that no other pipeline script writes, recomputed from the saved H1 and H2/H3 objects.
# Cited in outputs/results_stats.md. Two extra CAR fits (signed residual; pooled FP_within); no other refits.
#
#   A  sample: hauls, rectangles and years (H1, H2/H3); H2/H3 hauls per phase
#   B  H1: 1:1 log R², Pearson r / r², mean log bias, bias-removed R², over-prediction share; ratio by B_obs quartile;
#      share of negative residuals (H1 and H2/H3)
#   C  primary CAR model: rho and its admissible range, variance components, marginal / conditional R²;
#      phase slopes for the signed residual (diagnostic) vs the absolute residual (primary), with Bonferroni p
#   D  robustness: subsampling sign and sign + raw p < 0.05 shares; spatial-lag (Spec A) Wald z and p
#   E  B_obs source: H1 on the hauls FishGlob also has; in-house / FishGlob B_obs ratio (overall and by country)
#   G  figure inputs (Figures 2, 3, S2, S3): pooled FP_between (stored fit) and pooled FP_within (one extra CAR fit)
#      slopes; CAR fitted lines with fixed-effect 95% bands (pooled and phase-specific); trawling hours and basin fishing
#      pressure (mean ln(hours + 1) over the 158 rectangles) per year;
#      the per-haul H2/H3 analysis set
#
# Inputs from eeos_output_dir() (EEOS_OUTPUT_DIR; unset = outputs/): haul_eeos_predictions.rds,
# haul_h1_benchmarks.rds, phase_v2_reporting_model_objects.rds, phase_v2_fp_slopes_by_phase.csv,
# h2h3_car_subsampling_iterations.csv, spec_a_car_identifiability_coefs.csv, h2_couce_year_effort.rds.
# Outputs: <eeos_output_dir()>/results_stats/*.csv.
#
# Run from the repo root after the H1, H2/H3 and robustness scripts: Rscript --vanilla pipeline/run_results_stats.R
if (dir.exists(".R_libs")) .libPaths(c(normalizePath(".R_libs"), .libPaths()))   # project-local spaMM, as the H2/H3 scripts
suppressPackageStartupMessages({ library(dplyr); library(readr) })
for (f in c("h1_common.R", "h2_common.R", "h2h3_feasibility_helpers.R", "h2h3_within_between_helpers.R")) {
  source(file.path("pipeline", "R", f))
}

in_dir <- eeos_output_dir(".")
out <- file.path(in_dir, "results_stats")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
options(width = 200)

pred <- readRDS(file.path(in_dir, "haul_eeos_predictions.rds"))
bench <- readRDS(file.path(in_dir, "haul_h1_benchmarks.rds"))
rep_obj <- readRDS(file.path(in_dir, "phase_v2_reporting_model_objects.rds"))
dat <- rep_obj$data
fit <- rep_obj$fit_wb_car_v2

h1_metrics <- function(p) {
  y <- log(p$B_obs); x <- log(p$B_pred); r <- y - x; st <- sum((y - mean(y))^2)
  tibble(hauls = nrow(p), log_r2_1to1 = 1 - sum(r^2) / st, pearson_r = cor(y, x), pearson_r2 = cor(y, x)^2,
         mean_log_bias = mean(r), bias_removed_r2 = 1 - sum((r - mean(r))^2) / st,
         median_Bpred_over_Bobs = median(p$B_pred / p$B_obs))
}

# ---- A. Sample ---------------------------------------------------------------------------------------------------
yrs <- function(y) c(n_years = length(unique(y)), first = min(y), last = max(y))
a <- bind_rows(
  tibble(set = "H1", hauls = nrow(bench), rectangles = n_distinct(bench$stat_rec), !!!as.list(yrs(bench$year))),
  tibble(set = "H2/H3", hauls = nrow(dat), rectangles = n_distinct(dat$stat_rec), !!!as.list(yrs(dat$year)))
)
write_csv(a, file.path(out, "A_sample.csv"))
a_phase <- as.data.frame(dat) %>% count(phase_v2, name = "hauls")
write_csv(a_phase, file.path(out, "A_hauls_by_phase.csv"))

# ---- B. H1 -------------------------------------------------------------------------------------------------------
y <- log(bench$B_obs); x <- log(bench$B_pred); xp <- bench$ln_E_calibrated
st <- sum((y - mean(y))^2); r <- y - x
b1 <- tibble(
  hauls = nrow(bench),
  pearson_r_log = cor(y, x), pearson_r2_log = cor(y, x)^2,
  log_r2_1to1 = 1 - sum(r^2) / st, mean_log_bias = mean(r),
  bias_removed_r2 = 1 - sum((r - mean(r))^2) / st,
  median_Bpred_over_Bobs = median(bench$B_pred / bench$B_obs),
  share_overpredicted = mean(bench$B_pred > bench$B_obs),
  n_overpredicted = sum(bench$B_pred > bench$B_obs),
  prod_log_r2_1to1 = 1 - sum((y - xp)^2) / st, prod_pearson_r2_log = cor(y, xp)^2
)
write_csv(b1, file.path(out, "B_h1_metrics.csv"))

qb <- quantile(bench$B_obs, c(0, .25, .5, .75, 1), names = FALSE)
b2 <- bench %>% mutate(quartile = cut(B_obs, qb, include.lowest = TRUE, labels = paste0("Q", 1:4))) %>%
  group_by(quartile) %>%
  summarise(hauls = n(), B_obs_min_g = min(B_obs), B_obs_max_g = max(B_obs),
            median_Bpred_over_Bobs = median(B_pred / B_obs), share_overpredicted = mean(B_pred > B_obs),
            .groups = "drop") %>%
  mutate(lower_boundary_g = qb[1:4], upper_boundary_g = qb[2:5])
write_csv(b2, file.path(out, "B_h1_ratio_by_Bobs_quartile.csv"))

b3 <- tibble(set = c("H1 hauls", "H2/H3 hauls"), hauls = c(nrow(pred), nrow(dat)),
             share_negative_residual = c(mean(pred$residual < 0), mean(dat$residual < 0)))
write_csv(b3, file.path(out, "B_share_negative_residual.csv"))

# ---- C. Primary CAR model: rho, variance components, R² -------------------------------------------------------------
rp <- spaMM::get_ranPars(fit)
rho <- rp$corrPars[[1]]$rho; lambda <- unname(rp$lambda); phi <- rp$phi
rho_range <- attr(rp, "moreargs")[[1]]$rhorange
W <- rep_obj$adjMatrix
# spaMM adjacency: precision of the rectangle effects = (I - rho W) / lambda
Sigma <- lambda * solve(diag(nrow(W)) - rho * W)
rect_var <- setNames(diag(Sigma), rownames(W))
var_random <- mean(rect_var[as.character(dat$stat_rec)])          # haul-weighted mean marginal variance
X <- stats::model.matrix(fit)
var_fixed <- var(as.vector(X %*% spaMM::fixef(fit)))
tot <- var_fixed + var_random + phi
v_blup <- var(as.vector(unlist(spaMM::ranef(fit))))[1]
c1 <- tibble(
  hauls = nrow(dat), rectangles = nrow(W), rho = rho, rho_lower = rho_range[1], rho_upper = rho_range[2],
  rho_share_of_upper = rho / rho_range[2], lambda = lambda, phi_residual_var = phi,
  mean_marginal_var_rect_effect = var_random, var_fixed = var_fixed,
  r2_marginal = var_fixed / tot, r2_conditional = (var_fixed + var_random) / tot,
  var_of_rect_BLUPs = v_blup, logLik_REML = as.numeric(stats::logLik(fit))
)
write_csv(c1, file.path(out, "C_car_variance_r2.csv"))

# ---- C. Signed residual (diagnostic) vs absolute residual (primary): same data, adjacency and formula ------------------
d <- as.data.frame(dat)
d$stat_rec <- factor(as.character(d$stat_rec), levels = rownames(W))
fit_signed <- spaMM::fitme(residual ~ FP_between * phase_v2 + FP_within * phase_v2 + adjacency(1 | stat_rec),
                           data = d, adjMatrix = W, method = "REML")
ph <- levels(d$phase_v2)
phase_slopes <- function(f, resp) bind_rows(
  extract_wb_phase_slopes_spamm(f, "FP_between", "car", "H2", phases = ph),
  extract_wb_phase_slopes_spamm(f, "FP_within", "car", "H3", phases = ph)
) %>% transmute(response = resp, component, phase, slope = fp_slope, se = fp_slope_se,
                p_raw = 2 * pnorm(-abs(fp_slope / fp_slope_se)), p_bonf = pmin(1, 4 * p_raw))
c2 <- bind_rows(phase_slopes(fit_signed, "signed residual"), phase_slopes(fit, "abs_residual (primary)"))
write_csv(c2, file.path(out, "C_car_signed_vs_abs.csv"))

# ---- D. Subsampling: % matching the full-sample sign, and sign + raw p < 0.05 -------------------------------------------
it <- read_csv(file.path(in_dir, "h2h3_car_subsampling_iterations.csv"), show_col_types = FALSE)
full <- read_csv(file.path(in_dir, "phase_v2_fp_slopes_by_phase.csv"), show_col_types = FALSE) %>%
  filter(model_id == "wb_car_v2") %>%
  transmute(hypothesis = ifelse(component == "FP_between", "H2", "H3"), phase, full_slope = fp_slope, full_p = p_value)
d1 <- it %>% filter(converged) %>% inner_join(full, by = c("hypothesis", "phase")) %>%
  group_by(hypothesis, phase, retention = keep_frac) %>%
  summarise(n_converged = n(), full_slope = first(full_slope), full_p = first(full_p),
            pct_sign_match = 100 * mean(sign(fp_slope) == sign(full_slope)),
            pct_sign_match_and_p05 = 100 * mean(sign(fp_slope) == sign(full_slope) & p_value < 0.05),
            .groups = "drop") %>% arrange(hypothesis, phase, desc(retention))
n_att <- it %>% count(hypothesis, phase, retention = keep_frac, name = "n_attempted")
d1 <- left_join(d1, n_att, by = c("hypothesis", "phase", "retention"))
write_csv(d1, file.path(out, "D_subsampling_sign_p05.csv"))

# ---- D. Spatial lag (CAR + kNN lag): Wald z and p for the local and lag slopes ------------------------------------------
lag <- read_csv(file.path(in_dir, "spec_a_car_identifiability_coefs.csv"), show_col_types = FALSE) %>%
  transmute(term, phase, estimate, se, z = estimate / se, p_raw = 2 * pnorm(-abs(z)))
write_csv(lag, file.path(out, "D_spatial_lag_slopes.csv"))

# ---- E. B_obs source: FishGlob-matched hauls and in-house / FishGlob B_obs -------------------------------------------
if (!all(pred$B_obs_source == "inhouse")) stop("Section E expects in-house B_obs (EEOS_BOBS_SOURCE=inhouse)")
matched <- pred %>% filter(!is.na(B_obs_fishglob))
e1 <- bind_rows(h1_metrics(pred) %>% mutate(set = "all H1 hauls"),
                h1_metrics(matched) %>% mutate(set = "FishGlob-matched hauls (filter, no refit)")) %>% relocate(set)
write_csv(e1, file.path(out, "E_h1_fishglob_matched.csv"))
country <- function(k) vapply(strsplit(k, "_"), `[`, "", 4)
write_csv(pred %>% filter(is.na(B_obs_fishglob)) %>% count(Country = country(haul_key), Year = year, name = "hauls"),
          file.path(out, "E_hauls_without_fishglob_by_country_year.csv"))
ratio <- matched$B_obs / matched$B_obs_fishglob
qs <- quantile(ratio, c(0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99), names = FALSE)
e2 <- tibble(hauls = length(ratio), p01 = qs[1], p05 = qs[2], p25 = qs[3], median = qs[4], p75 = qs[5],
             p95 = qs[6], p99 = qs[7], share_0.9_1.1 = mean(ratio >= 0.9 & ratio <= 1.1),
             share_gt_1.5 = mean(ratio > 1.5), share_lt_0.67 = mean(ratio < 1 / 1.5))
write_csv(e2, file.path(out, "E_bobs_inhouse_over_fishglob.csv"))
e3 <- matched %>% mutate(ratio = B_obs / B_obs_fishglob, Country = country(haul_key)) %>% group_by(Country) %>%
  summarise(hauls = n(), median_ratio = median(ratio), p05 = quantile(ratio, .05), p95 = quantile(ratio, .95),
            .groups = "drop")
write_csv(e3, file.path(out, "E_bobs_inhouse_over_fishglob_by_country.csv"))


# ---- G. Figure inputs: pooled slopes, CAR fitted lines, trawling hours ------------------------------------------------
# Pooled FP_between: the fit stored by run_h2h3_phase_v2_reporting.R (no refit). Pooled FP_within: its mirror image,
# fitted here on the same data, adjacency and REML. Fitted lines are fixed-effect predictions (rectangle effects at 0)
# with 95% bands from the fixed-effect covariance; every other model-matrix column is held at its mean over the hauls
# used (all hauls for the pooled lines, so phases are averaged by their haul shares; the phase's hauls for the
# phase-specific lines of the primary model).
fit_pb <- rep_obj$fit_pooled_between_car_v2
form_pw <- abs_residual ~ FP_between * phase_v2 + FP_within + adjacency(1 | stat_rec)
fit_pw <- spaMM::fitme(form_pw, data = d, adjMatrix = W, method = "REML")
formula_text <- function(f) paste(deparse(stats::formula(f), width.cutoff = 500L), collapse = "")
pooled_row <- function(f, term, model) {
  b <- spaMM::fixef(f)[[term]]; se <- sqrt(diag(as.matrix(stats::vcov(f))))[[term]]
  tibble(model = model, formula = formula_text(f), term = term, slope = b, se = se, z = b / se,
         p = 2 * pnorm(-abs(b / se)), ci_lo = b - 1.96 * se, ci_hi = b + 1.96 * se,
         hauls = nrow(d), rectangles = nlevels(droplevels(d$stat_rec)))
}
g1 <- bind_rows(pooled_row(fit_pb, "FP_between", "pooled FP_between (H2)"),
                pooled_row(fit_pw, "FP_within", "pooled FP_within (H3)"))
write_csv(g1, file.path(out, "G_pooled_slopes.csv"))

# Fixed-effect prediction over a grid of `pred` values: rows = hauls in `rows`, model matrix linear in `pred`.
car_line <- function(f, rows, pred, n = 101) {
  rhs <- stats::delete.response(stats::terms(stats::update(stats::formula(f), . ~ . - adjacency(1 | stat_rec))))
  mm <- function(v) { nd <- d[rows, ]; nd[[pred]] <- v; stats::model.matrix(rhs, nd) }
  X0 <- colMeans(mm(0)); dX <- colMeans(mm(1)) - X0
  beta <- spaMM::fixef(f); V <- as.matrix(stats::vcov(f))
  stopifnot(identical(names(X0), names(beta)),
            isTRUE(all.equal(stats::model.matrix(rhs, d[rows, ]), stats::model.matrix(f)[rows, , drop = FALSE],
                             check.attributes = FALSE)))   # same design as the fit
  x <- seq(min(d[rows, pred]), max(d[rows, pred]), length.out = n)
  X <- outer(x, dX) + matrix(X0, n, length(X0), byrow = TRUE)
  fit_v <- as.vector(X %*% beta); se <- sqrt(rowSums((X %*% V) * X))
  tibble(predictor = pred, x = x, fit = fit_v, se = se, lo = fit_v - 1.96 * se, hi = fit_v + 1.96 * se,
         slope_check = sum(dX * beta))
}
all_rows <- seq_len(nrow(d))
g2 <- bind_rows(car_line(fit_pb, all_rows, "FP_between") %>% mutate(model = "pooled FP_between (H2)"),
                car_line(fit_pw, all_rows, "FP_within") %>% mutate(model = "pooled FP_within (H3)")) %>%
  relocate(model)
write_csv(g2, file.path(out, "G_pooled_lines.csv"))
g3 <- bind_rows(lapply(ph, function(p) bind_rows(
  car_line(fit, which(d$phase_v2 == p), "FP_between"), car_line(fit, which(d$phase_v2 == p), "FP_within")
) %>% mutate(phase = p))) %>% relocate(phase)
write_csv(g3, file.path(out, "G_phase_lines.csv"))

# Couce trawling hours per year over the rectangles of the H2/H3 analysis set (all of them, whether or not they had a
# haul that year): total hours, and basin fishing pressure = mean ln(hours + 1) across the 158 rectangles (the model's
# units). Couce lists only rectangle-years with effort (no zero rows), so a missing rectangle-year counts as 0 hours
# (ln 1 = 0), as in the supervisor's example script; basin_fp_records_only averages the rectangles with a record.
rects <- levels(droplevels(d$stat_rec))
yrs_g <- seq(min(d$year), max(d$year))
g4 <- expand.grid(stat_rec = rects, year = yrs_g, stringsAsFactors = FALSE) %>%
  left_join(readRDS(file.path(in_dir, "h2_couce_year_effort.rds")) %>% select(stat_rec, year, hours_total),
            by = c("stat_rec", "year")) %>%
  group_by(year) %>%
  summarise(rectangles_with_record = sum(!is.na(hours_total)),
            basin_fp = mean(log(coalesce(hours_total, 0) + 1)),
            basin_fp_records_only = mean(log(hours_total + 1), na.rm = TRUE),
            hours_total = sum(hours_total, na.rm = TRUE), .groups = "drop") %>%
  relocate(year, hours_total)
write_csv(g4, file.path(out, "G_hours_by_year.csv"))

# Per-haul H2/H3 analysis set (the rows the CAR models were fitted to), for the figure scripts
g5 <- d %>% transmute(haul_key, year, stat_rec = as.character(stat_rec), phase_v2 = as.character(phase_v2),
                      rect_lon, rect_lat, abs_residual, FP_between, FP_within, hours_total)
write_csv(g5, file.path(out, "G_h2h3_hauls.csv"))

# ---- Print --------------------------------------------------------------------------------------------------------
cat("Input:", in_dir, "\n\n")
for (nm in c("a", "a_phase", "b1", "b2", "b3", "c1", "c2", "d1", "lag", "e1", "e2", "g1", "g4")) {
  cat("--", nm, "\n"); print(as.data.frame(get(nm)), digits = 4); cat("\n")
}
cat("Saved:", out, "\n")
