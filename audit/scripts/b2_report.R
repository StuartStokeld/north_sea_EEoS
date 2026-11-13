# B2 (in-house B_obs, v3 lookup) report items, from the B2 run folder. One extra CAR fit (signed residual).
#   (a) share of negative residuals; (b) primary CAR slopes, signed vs absolute residual;
#   (c) H1 metrics on the FishGlob-matched hauls (filter, no refit); (d) B2 / FishGlob B_obs ratio;
#   (e) share of individuals and B2 biomass in the F-A11 entries (SL / untyped / other records used as TL).
# Run from the repo root: Rscript audit/scripts/b2_report.R outputs/variants/B2
suppressPackageStartupMessages({ library(dplyr); library(readr) })
for (f in c("h1_common.R", "datras_constants.R", "datras_hl_helpers.R", "datras_state_helpers.R",
            "datras_csv_import.R", "datras_hh_helpers.R", "h2_common.R", "h2h3_feasibility_helpers.R",
            "h2h3_within_between_helpers.R")) source(file.path("pipeline", "R", f))
args <- commandArgs(trailingOnly = TRUE)
B2 <- if (length(args)) args[1] else "outputs/variants/B2"
out_dir <- "audit/outputs/branch_b"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
md <- character(0)
tab <- function(df, digits = 4) {
  df <- as.data.frame(df)
  for (j in seq_along(df)) if (is.double(df[[j]])) df[[j]] <- signif(df[[j]], digits)
  c(paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1, function(r) paste0("| ", paste(trimws(r), collapse = " | "), " |")), "")
}
h1 <- function(p) {
  y <- log(p$B_obs); x <- log(p$B_pred); r <- y - x; st <- sum((y - mean(y))^2)
  tibble(hauls = nrow(p), log_r2_1to1 = 1 - sum(r^2) / st, pearson_r = cor(y, x), mean_log_bias = mean(r),
         bias_removed_r2 = 1 - sum((r - mean(r))^2) / st, median_Bpred_over_Bobs = median(p$B_pred / p$B_obs))
}

pred <- readRDS(file.path(B2, "haul_eeos_predictions.rds"))
stopifnot(all(pred$B_obs_source == "inhouse"))

# (a)
rep_obj <- readRDS(file.path(B2, "phase_v2_reporting_model_objects.rds"))
dat <- rep_obj$data
a <- tibble(set = c("H1 hauls", "H2/H3 hauls"), hauls = c(nrow(pred), nrow(dat)),
            share_negative_residual = c(mean(pred$residual < 0), mean(dat$residual < 0)))
md <- c(md, "## (a) Share of negative residuals (ln B_obs − ln B_pred < 0, i.e. EEoS over-predicts)", "", tab(a))

# (b) signed-residual CAR, same data, adjacency and formula as the primary (abs) fit
adj <- rep_obj$adjMatrix
d <- as.data.frame(dat)
d$stat_rec <- factor(as.character(d$stat_rec), levels = rownames(adj))
fit_signed <- spaMM::fitme(residual ~ FP_between * phase_v2 + FP_within * phase_v2 + adjacency(1 | stat_rec),
                           data = d, adjMatrix = adj, method = "REML")
ph <- levels(d$phase_v2)
sl <- function(fit, resp) bind_rows(
  extract_wb_phase_slopes_spamm(fit, "FP_between", "car", "H2", phases = ph),
  extract_wb_phase_slopes_spamm(fit, "FP_within", "car", "H3", phases = ph)
) %>% transmute(response = resp, component, phase, slope = fp_slope, se = fp_slope_se,
                p_raw = 2 * pnorm(-abs(fp_slope / fp_slope_se)), p_bonf = pmin(1, 4 * p_raw))
b <- bind_rows(sl(fit_signed, "signed residual"), sl(rep_obj$fit_wb_car_v2, "abs_residual (primary)"))
write_csv(b, file.path(out_dir, "b2_car_signed_vs_abs.csv"))
bw <- b %>% mutate(cell = sprintf("%+.4f (%.4f) p_bonf %.2g%s", slope, se, p_bonf,
                                  ifelse(p_bonf < 0.05, " **", ifelse(p_raw < 0.05, " *", "")))) %>%
  select(component, phase, response, cell) %>% tidyr::pivot_wider(names_from = response, values_from = cell)
md <- c(md, "## (b) Primary CAR slopes, signed vs absolute residual (B2)", "", tab(bw),
        "`*` raw p < 0.05; `**` Bonferroni p < 0.05 (×4 per family).", "")

# (c) H1 on the FishGlob-matched hauls (filter only)
matched <- pred %>% filter(!is.na(B_obs_fishglob))
c_tab <- bind_rows(h1(pred) %>% mutate(set = "B2 all hauls"),
                   h1(matched) %>% mutate(set = "B2, FishGlob-matched hauls (filter)")) %>%
  relocate(set)
write_csv(c_tab, file.path(out_dir, "b2_h1_matched.csv"))
extra <- pred %>% filter(is.na(B_obs_fishglob)) %>%
  mutate(Country = sapply(strsplit(haul_key, "_"), `[`, 4), Year = year)
extra_tab <- extra %>% count(Country, name = "hauls") %>% arrange(desc(hauls))
extra_cy <- extra %>% count(Country, Year, name = "hauls")
write_csv(extra_cy, file.path(out_dir, "b2_extra_hauls_by_country_year.csv"))
md <- c(md, "## (c) H1 metrics on the FishGlob-matched hauls (filter, no refit)", "", tab(c_tab),
        sprintf("B2 hauls without FishGlob B_obs: %d (by country below; by country × year in `b2_extra_hauls_by_country_year.csv`).", nrow(extra)), "",
        tab(extra_tab))

# (d) B2 / FishGlob B_obs
r <- matched$B_obs / matched$B_obs_fishglob
qs <- quantile(r, c(0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99))
d_tab <- tibble(hauls = length(r), p01 = qs[1], p05 = qs[2], p25 = qs[3], median = qs[4], p75 = qs[5],
                p95 = qs[6], p99 = qs[7], share_0.9_1.1 = mean(r >= 0.9 & r <= 1.1),
                share_gt_1.5 = mean(r > 1.5), share_lt_0.67 = mean(r < 1 / 1.5))
by_c <- matched %>% mutate(ratio = B_obs / B_obs_fishglob, Country = sapply(strsplit(haul_key, "_"), `[`, 4)) %>%
  group_by(Country) %>% summarise(hauls = n(), median_ratio = median(ratio), p05 = quantile(ratio, .05),
                                  p95 = quantile(ratio, .95), .groups = "drop")
write_csv(matched %>% transmute(haul_key, year, B_obs_b2 = B_obs, B_obs_fishglob, ratio = B_obs / B_obs_fishglob),
          file.path(out_dir, "b2_vs_fishglob_bobs_by_haul.csv"))
md <- c(md, "## (d) B2 / FishGlob B_obs (FishGlob as published, NA taxon weights counted as 0)", "", tab(d_tab), tab(by_c))

# (e) F-A11 entries
lw <- read_csv("outputs/fishbase_lw_lookup_v3.csv", show_col_types = FALSE)
fa11 <- lw %>% filter(fallback_level %in% c("SL_needs_conversion", "type_unknown", "other_review", "FL_needs_conversion"))
al <- suppressMessages(load_aligned_hl("."))
bins <- add_lw_mass_to_bins(clean_hl_raw(al$hl), lw) %>% filter(haul_key %in% pred$haul_key)
e_sp <- bins %>% filter(AphiaID %in% fa11$aphia_id) %>% group_by(aphia_id = AphiaID) %>%
  summarise(individuals = sum(NumberAtLength), biomass_g = sum(NumberAtLength * mass_g), hauls = n_distinct(haul_key),
            .groups = "drop") %>%
  right_join(fa11 %>% select(aphia_id, accepted_name, fallback_level, Type, a_final, b_final), by = "aphia_id") %>%
  mutate(across(c(individuals, biomass_g, hauls), ~ coalesce(.x, 0)),
         share_individuals = individuals / sum(bins$NumberAtLength),
         share_biomass = biomass_g / sum(bins$NumberAtLength * bins$mass_g)) %>% arrange(desc(biomass_g))
e_tot <- tibble(entries = nrow(fa11), share_individuals = sum(e_sp$individuals) / sum(bins$NumberAtLength),
                share_B2_biomass = sum(e_sp$biomass_g) / sum(bins$NumberAtLength * bins$mass_g),
                hauls_with_any = n_distinct(bins$haul_key[bins$AphiaID %in% fa11$aphia_id]),
                max_share_of_one_haul_biomass = {
                  hb <- bins %>% group_by(haul_key) %>% summarise(f = sum((NumberAtLength * mass_g)[AphiaID %in% fa11$aphia_id]) / sum(NumberAtLength * mass_g))
                  max(hb$f)
                })
write_csv(e_sp, file.path(out_dir, "b2_fa11_entries.csv"))
md <- c(md, "## (e) F-A11 entries (SL / untyped / other records used as TL), share in the B2 H1 hauls", "",
        tab(e_tot), tab(e_sp %>% select(accepted_name, fallback_level, Type, a_final, b_final, individuals, hauls, share_individuals, share_biomass)))
writeLines(md, file.path(out_dir, "b2_report.md"))
cat(md, sep = "\n")
