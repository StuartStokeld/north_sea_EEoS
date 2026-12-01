# Build EEoS haul-level B predictions (Hypothesis 1)
# S, N, E (normalised) from the DATRAS haul state (see build_datras_state_variables.R).
#
# B_obs source (EEOS_BOBS_SOURCE):
#   inhouse  (default, primary): B_obs = sum of raw count x a*L^b over the same length bins, species pool,
#            ICES midpoints, DataType conversion and LW lookup as E (B_inhouse_g); stat_rec from HH
#            StatisticalRectangle. All effort-kept DATRAS hauls; no FishGlob match required.
#            EEOS_HAUL_SET=fishglob_matched restricts to hauls that also have FishGlob B_obs (comparison).
#   fishglob (sensitivity): FishGlob haul biomass, with taxon weights that FishGlob left NA filled from the
#            DATRAS lengths and FishGlob's own LW table (fishglob_fill_missing_weights()).
# Outputs go to eeos_output_dir() (EEOS_OUTPUT_DIR; default outputs/).

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(reticulate)
})

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg) > 0L) {
  normalizePath(dirname(sub("^--file=", "", file_arg)), winslash = "/", mustWork = TRUE)
} else if (dir.exists("R")) {
  normalizePath(getwd(), winslash = "/", mustWork = TRUE)
} else {
  stop("Run from pipeline/ or Rscript pipeline/build_eeos_predictions.R")
}
source(file.path(script_dir, "R", "h1_common.R"))
source(file.path(script_dir, "R", "h1_join_helpers.R"))
source(file.path(script_dir, "R", "datras_constants.R"))
source(file.path(script_dir, "R", "datras_hl_helpers.R"))
source(file.path(script_dir, "R", "datras_csv_import.R"))
source(file.path(script_dir, "R", "datras_hh_helpers.R"))
project_root <- get_project_root_from(script_dir)

path_fishglob <- file.path(
  project_root, "FishGlob_data", "outputs", "Cleaned_data", "NS-IBTS_clean.RData"
)
path_datras_state <- file.path(eeos_output_dir(project_root), "datras_haul_state.rds")
path_biomass_py <- file.path(project_root, "equation_of_state", "biomass.py")
path_venv_python <- file.path(project_root, ".venv", "bin", "python")
path_out_state <- file.path(eeos_output_dir(project_root), "haul_state_variables.rds")
path_out_preds <- file.path(eeos_output_dir(project_root), "haul_eeos_predictions.rds")
path_out_failed <- file.path(eeos_output_dir(project_root), "eeos_failed_hauls.rds")
path_out_dropout <- file.path(eeos_output_dir(project_root), "h1_dropout_summary.csv")
path_out_join_gaps <- file.path(eeos_output_dir(project_root), "h1_join_gaps.csv")
path_out_filter_excl <- file.path(eeos_output_dir(project_root), "h1_filter_exclusions.csv")
path_out_bobs <- file.path(eeos_output_dir(project_root), "h1_bobs_source_summary.csv")
path_out_fill <- file.path(eeos_output_dir(project_root), "h1_fishglob_fill_by_haul.csv")
path_fishglob_lw <- file.path(project_root, "FishGlob_data", "length_weight", "length.weight_DATRAS_3August2023.csv")

bobs_source <- Sys.getenv("EEOS_BOBS_SOURCE", "inhouse")
haul_set <- Sys.getenv("EEOS_HAUL_SET", "all")
if (!bobs_source %in% c("inhouse", "fishglob")) stop("EEOS_BOBS_SOURCE must be inhouse or fishglob")
if (!haul_set %in% c("all", "fishglob_matched")) stop("EEOS_HAUL_SET must be all or fishglob_matched")
if (bobs_source == "fishglob" && haul_set != "all") stop("EEOS_HAUL_SET applies to EEOS_BOBS_SOURCE=inhouse only")
cat("B_obs source:", bobs_source, "| haul set:", haul_set, "| output dir:", eeos_output_dir(project_root), "\n")

stopifnot(
  file.exists(path_fishglob),
  file.exists(path_datras_state),
  file.exists(path_biomass_py),
  file.exists(path_venv_python)
)

# ---------------------------------------------------------------------------
# 1. Load FishGlob haul biomass (grams) + join key: the B_obs for "fishglob", the comparison and the
#    matched haul set for "inhouse"
# ---------------------------------------------------------------------------
fishglob_haul <- build_fishglob_haul_table(path_fishglob)
n_fishglob_hauls <- nrow(fishglob_haul)
fill_summary <- NULL

if (bobs_source == "fishglob") {
  stopifnot(file.exists(path_fishglob_lw))
  fg_env <- new.env(parent = emptyenv())
  load(path_fishglob, envir = fg_env)
  fg_rows <- fg_env$data %>% filter(quarter == 1L, year >= 1985L, year <= 2015L)
  window <- haul_dur_window()
  aligned <- align_hl_to_hh(
    readRDS(file.path(eeos_shared_dir(project_root), "datras_hl_raw.rds")),
    readRDS(file.path(eeos_shared_dir(project_root), "datras_hh_raw.rds")),
    dur_min = window[["min"]], dur_max = window[["max"]]
  )
  fill_bins <- clean_hl_raw(aligned$hl, non_fish = integer(0))
  fill_summary <- fishglob_fill_missing_weights(fg_rows, fill_bins, read.csv(path_fishglob_lw))
  fishglob_haul <- fishglob_haul %>%
    left_join(fill_summary, by = "join_key") %>%
    mutate(B_obs_unfilled = B_obs, B_obs = B_obs + coalesce(B_fill_g, 0))
  write.csv(fill_summary, path_out_fill, row.names = FALSE)
  cat(sprintf(
    "FishGlob NA taxon weights: %d haul x taxon records in %d hauls; filled %d; unfilled (no lengths) %d\n",
    sum(fill_summary$n_na_taxa), nrow(fill_summary), sum(fill_summary$n_filled), sum(fill_summary$n_unfilled)
  ))
}

# ---------------------------------------------------------------------------
# 2. Prepare DATRAS state (valid E only) and join — null-E fix
# ---------------------------------------------------------------------------
datras_state <- readRDS(path_datras_state)
n_datras_total <- nrow(datras_state)
datras_ready <- prepare_datras_for_join(datras_state)
n_datras_ready <- nrow(datras_ready)
n_datras_excluded_prejoin <- n_datras_total - n_datras_ready

if (bobs_source == "fishglob") {
  haul_joined <- join_fishglob_datras(fishglob_haul, datras_ready) %>%
    mutate(haul_key = join_key, B_obs_fishglob = B_obs)
} else {
  haul_joined <- build_inhouse_haul_table(datras_ready, fishglob_haul)
  if (haul_set == "fishglob_matched") {
    haul_joined <- haul_joined %>% filter(!is.na(B_obs_fishglob))
  }
}
n_joined <- nrow(haul_joined)
n_unmatched_fishglob <- n_fishglob_hauls - sum(fishglob_haul$join_key %in% haul_joined$join_key)
write.csv(
  tibble(
    bobs_source = bobs_source, haul_set = haul_set,
    n_datras_ready = n_datras_ready, n_fishglob_hauls = n_fishglob_hauls, n_joined = n_joined,
    n_with_fishglob_bobs = sum(!is.na(haul_joined$B_obs_fishglob)),
    n_fishglob_na_weight_hauls = if (is.null(fill_summary)) NA_integer_ else nrow(fill_summary),
    n_fishglob_unfilled_taxa = if (is.null(fill_summary)) NA_integer_ else sum(fill_summary$n_unfilled)
  ),
  path_out_bobs, row.names = FALSE
)
n_null_e <- sum(is.na(haul_joined$E))

join_gaps <- summarise_join_gaps(fishglob_haul, datras_ready)
write.csv(join_gaps, path_out_join_gaps, row.names = FALSE)

cat("FishGlob hauls (Q1, 1985-2015):", n_fishglob_hauls, "\n")
cat("DATRAS hauls with valid E (pre-join):", n_datras_ready, "\n")
cat("DATRAS excluded before join (invalid E/m_min):", n_datras_excluded_prejoin, "\n")
cat("Hauls in the B_obs table (", bobs_source, ", ", haul_set, "): ", n_joined, "\n", sep = "")
cat("Unmatched FishGlob hauls:", n_unmatched_fishglob, "\n")
cat("Null E after join:", n_null_e, "\n")
stopifnot(n_null_e == 0L)

haul_state_variables <- select_haul_state_columns(haul_joined)

saveRDS(haul_state_variables, path_out_state)
cat("Saved", path_out_state, "\n")

# ---------------------------------------------------------------------------
# 4. Apply filters (EEoS input validation)
# ---------------------------------------------------------------------------
haul_joined$exclusion_reason <- classify_eeos_exclusion(haul_joined)
excluded_hauls <- haul_joined %>%
  filter(exclusion_reason != "passed") %>%
  select(haul_id, join_key, year, stat_rec, S, N, E, B_obs, exclusion_reason)
write.csv(excluded_hauls, path_out_filter_excl, row.names = FALSE)

haul_filtered <- filter_eeos_inputs(haul_joined)

n_filtered <- nrow(haul_filtered)
n_dropped <- n_joined - n_filtered

dropout_summary <- tibble(
  stage = c(
    "fishglob_q1_hauls",
    "datras_valid_E",
    "matched_datras_state",
    "null_E_after_join",
    "failed_eeos_filters",
    "eeos_predictions"
  ),
  n_hauls = c(
    n_fishglob_hauls,
    n_datras_ready,
    n_joined,
    n_null_e,
    n_dropped,
    NA_integer_
  )
)
write.csv(dropout_summary, path_out_dropout, row.names = FALSE)

cat("Saved", path_out_join_gaps, "(", nrow(join_gaps), "unmatched hauls )\n")
cat("Saved", path_out_filter_excl, "(", nrow(excluded_hauls), "excluded )\n")

cat("Hauls passing all filters:", n_filtered, "\n")
if (n_dropped > 0L) {
  cat("Hauls dropped at filter step:", n_dropped, "\n")
  if (n_null_e > 0L) {
    cat("  (includes ", n_null_e, " with NA E from join)\n", sep = "")
  }
}

# ---------------------------------------------------------------------------
# 5. Configure Python and load biomass.py
# ---------------------------------------------------------------------------
use_python(path_venv_python, required = TRUE)
source_python(path_biomass_py)

# biomass.py's own constraint check (mete_lambdas, thresh = 0.05) only prints a message, and it tests the
# signed deviation (con > thresh), so solves that undershoot a constraint pass silently. We therefore
# recompute the METE constraints after every solve and keep the maximum ABSOLUTE relative deviation
# (audit finding F-A16). Upstream biomass.py is not modified.
EEOS_MAX_CONSTRAINT_DEV <- 0.05

py_run_string("
def predict_biomass_checked(S, N, E):
    import pandas as pd, numpy as np
    s = pd.Series({'S': float(S), 'N': float(N), 'E': float(E)})
    b = biomass(s)
    con = constraints(mete_lambdas(s, thresh=False), s)
    return [float(b), float(np.max(np.abs(con)))]
")

predict_biomass <- function(S, N, E) {
  unlist(py$predict_biomass_checked(S, N, E))
}

# ---------------------------------------------------------------------------
# 6. Call EEoS per haul
# ---------------------------------------------------------------------------
predict_one_haul <- function(row) {
  tryCatch(
    {
      solved <- predict_biomass(row$S, row$N, row$E)
      B_pred_norm <- solved[1]
      max_abs_constraint_dev <- solved[2]
      if (!is.finite(B_pred_norm) || B_pred_norm <= 0) {
        stop("Non-finite or non-positive B_pred_norm")
      }
      if (!is.finite(max_abs_constraint_dev) || max_abs_constraint_dev > EEOS_MAX_CONSTRAINT_DEV) {
        stop(sprintf(
          "EEoS solve failed: max |constraint deviation| = %.4f (> %.2f)",
          max_abs_constraint_dev, EEOS_MAX_CONSTRAINT_DEV
        ))
      }
      B_pred <- B_pred_norm * row$m_min
      tibble(
        haul_id = row$haul_id,
        haul_key = row$haul_key,
        year = row$year,
        stat_rec = row$stat_rec,
        S = row$S,
        N = row$N,
        E = row$E,
        E_raw = row$E_raw,
        B_obs = row$B_obs,
        B_obs_source = bobs_source,
        B_obs_fishglob = row$B_obs_fishglob,
        B_pred_norm = B_pred_norm,
        B_pred = B_pred,
        max_abs_constraint_dev = max_abs_constraint_dev,
        m_min = row$m_min,
        m_min_method = row$m_min_method,
        min_epsilon = row$min_epsilon,
        n_species_with_lw = row$n_species_with_lw,
        ln_B_obs = log(B_obs),
        ln_B_pred = log(B_pred),
        ln_B_pred_norm = log(B_pred_norm),
        # Primary H1 residual (log grams); negative => EEoS over-predicts biomass.
        residual = log(B_obs) - log(B_pred),
        abs_residual = abs(log(B_obs) - log(B_pred)),
        residual_norm = log(B_obs) - log(B_pred_norm),
        abs_residual_norm = abs(log(B_obs) - log(B_pred_norm))
      )
    },
    error = function(e) {
      tibble(
        haul_id = row$haul_id,
        haul_key = row$haul_key,
        year = row$year,
        S = row$S,
        N = row$N,
        E = row$E,
        B_obs = row$B_obs,
        error_msg = conditionMessage(e)
      )
    }
  )
}

cat("Running EEoS predictions on", n_filtered, "hauls...\n")

results <- map(
  seq_len(n_filtered),
  function(i) {
    if (i %% 500 == 0) cat("  processed", i, "of", n_filtered, "\n")
    predict_one_haul(haul_filtered[i, ])
  }
)

results_df <- bind_rows(results)

if ("error_msg" %in% names(results_df)) {
  failed_hauls <- results_df %>% filter(!is.na(error_msg))
  haul_predictions <- results_df %>% filter(is.na(error_msg))
} else {
  failed_hauls <- tibble()
  haul_predictions <- results_df
}

# ---------------------------------------------------------------------------
# 7. Save outputs
# ---------------------------------------------------------------------------
saveRDS(haul_predictions, path_out_preds)
saveRDS(failed_hauls, path_out_failed)
dropout_summary$n_hauls[dropout_summary$stage == "eeos_predictions"] <- nrow(haul_predictions)
write.csv(dropout_summary, path_out_dropout, row.names = FALSE)
cat("Saved", path_out_preds, "\n")
cat("Saved", path_out_failed, "\n")
cat("Saved", path_out_dropout, "\n")

# ---------------------------------------------------------------------------
# 8. Summary statistics
# ---------------------------------------------------------------------------
cat("\n========== Summary ==========\n")
cat("Total hauls assembled (joined):", n_joined, "\n")
cat("Hauls passing all filters:", n_filtered, "\n")
cat("Hauls with successful EEoS prediction:", nrow(haul_predictions), "\n")
cat("Hauls failed to converge:", nrow(failed_hauls), "\n")
if (nrow(failed_hauls) > 0) {
  cat("  of which constraint deviation > ", EEOS_MAX_CONSTRAINT_DEV, ": ",
      sum(grepl("constraint deviation", failed_hauls$error_msg)), "\n", sep = "")
  for (i in seq_len(nrow(failed_hauls))) {
    cat("   ", failed_hauls$haul_id[i], "-", failed_hauls$error_msg[i], "\n")
  }
}
if (n_filtered > 0) {
  cat(
    "Convergence failure rate:",
    round(100 * nrow(failed_hauls) / n_filtered, 2), "%\n"
  )
}

if (nrow(haul_predictions) > 0) {
  norm_ok <- all(abs(haul_predictions$min_epsilon - 1) < 1e-10, na.rm = TRUE)
  cat("E normalisation check — min epsilon == 1:", norm_ok, "\n")
  cat(
    "Median B_pred/B_obs (systematic scale offset; not a unit bug):",
    round(median(haul_predictions$B_pred / haul_predictions$B_obs, na.rm = TRUE), 3), "\n"
  )
  cat(
    "Mean log residual (negative => EEoS over-predicts):",
    round(mean(haul_predictions$residual, na.rm = TRUE), 3), "\n"
  )
  cat(
    "OLS slope log(B_obs) ~ log(B_pred):",
    round(coef(lm(ln_B_obs ~ ln_B_pred, data = haul_predictions))[2], 3), "\n"
  )

  r2_scaled <- log_r2(haul_predictions$ln_B_obs, haul_predictions$ln_B_pred)
  r2_norm <- log_r2(haul_predictions$ln_B_obs, haul_predictions$ln_B_pred_norm)
  cor2_scaled <- log_cor2(haul_predictions$ln_B_obs, haul_predictions$ln_B_pred)

  cat("R² log scale (primary H1 metric, scaled B_pred):", round(r2_scaled, 4), "\n")
  cat("cor(log B)² (association only, not H1 R²):", round(cor2_scaled, 4), "\n")
  cat("R² (log scale, unscaled B_pred_norm):", round(r2_norm, 4), "\n")
  cat(
    "Median absolute residual (scaled):",
    round(median(haul_predictions$abs_residual, na.rm = TRUE), 4), "\n"
  )
  cat(
    "Median absolute residual (unscaled):",
    round(median(haul_predictions$abs_residual_norm, na.rm = TRUE), 4), "\n"
  )
}

cat("=============================\n")
