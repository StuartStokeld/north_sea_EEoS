# Results statistics for B2 that are not already in a pipeline output (recomputed from B2 objects).
# Run from the repo root: Rscript audit/scripts/results_stats_B2.R [outputs/variants/B2]
# Writes audit/outputs/results_stats_B2/*.csv (cited in outputs/results_stats_B2.md).
suppressPackageStartupMessages({ library(dplyr); library(readr) })
args <- commandArgs(trailingOnly = TRUE)
B2 <- if (length(args)) args[1] else "outputs/variants/B2"
out <- "audit/outputs/results_stats_B2"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

bench <- readRDS(file.path(B2, "haul_h1_benchmarks.rds"))
rep_obj <- readRDS(file.path(B2, "phase_v2_reporting_model_objects.rds"))
dat <- rep_obj$data
fit <- rep_obj$fit_wb_car_v2

# --- A. sample: years -------------------------------------------------------------------------
yrs <- function(y) c(n_years = length(unique(y)), first = min(y), last = max(y))
a <- bind_rows(
  tibble(set = "H1", hauls = nrow(bench), rectangles = n_distinct(bench$stat_rec), !!!as.list(yrs(bench$year))),
  tibble(set = "H2/H3", hauls = nrow(dat), rectangles = n_distinct(dat$stat_rec), !!!as.list(yrs(dat$year)))
)
write_csv(a, file.path(out, "A_sample.csv"))

# --- B. H1 ------------------------------------------------------------------------------------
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

# --- C. shared CAR model: variance components, rho, R² -----------------------------------------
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
print(a); print(as.data.frame(b1)); print(b2); print(as.data.frame(c1))

# --- D. subsampling: % matching full-sample slope sign, and sign + raw p < 0.05 -------------------
it <- read_csv(file.path(B2, "h2h3_car_subsampling_iterations.csv"), show_col_types = FALSE)
full <- read_csv(file.path(B2, "phase_v2_fp_slopes_by_phase.csv"), show_col_types = FALSE) %>%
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

# --- D. spatial lag (CAR + kNN lag): Wald z p for local and lag slopes ----------------------------
lag <- read_csv(file.path(B2, "spec_a_car_identifiability_coefs.csv"), show_col_types = FALSE) %>%
  transmute(term, phase, estimate, se, z = estimate / se, p_raw = 2 * pnorm(-abs(z)))
write_csv(lag, file.path(out, "D_spatial_lag_slopes.csv"))
print(d1, n = 30); print(lag)
