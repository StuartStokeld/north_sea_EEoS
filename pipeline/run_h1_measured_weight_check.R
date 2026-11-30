# H1 sensitivity: DATRAS measured catch weight (B_meas) vs B_obs on the H1 hauls. Standalone; changes no pipeline output.
#
# Inputs: the B2 run (haul_eeos_predictions.rds, in-house B_obs) from eeos_output_dir() (EEOS_OUTPUT_DIR; unset =
# outputs/), the shared effort-aligned HL/HH RDS + v3 LW lookup, and the 9 Nov 2026 DATRAS HL CSV (catch weights).
# The B_meas construction is taken from audit/scripts/measured_bobs_sensitivity.R (commit a93998f), with one change:
# sex rows of a category that carry different weights are summed (one weight per sex) instead of being invalid.
#
# 1. B_meas per haul, on the H1 hauls and each haul's S/N/E taxa (the taxa in the cleaned, effort-aligned HL bins):
#    - one SpeciesCategoryWeight (= CatCatchWgt) per haul x AphiaID x SpeciesCategory (= CatIdentifier); across sex
#      rows, identical weights count once, different weights are summed one per sex;
#    - DataType C: x HaulDur/60 (per hour -> per haul); grams;
#    - complete hauls only: every taxon/category has a valid weight (not NA, not -9, > 0).
# 2. Units: per country-year median(B_meas / B_obs) over complete hauls -> ok, x10 (0.05-0.2) or x100 (< 0.05).
#    Nothing is dropped here except in the metrics, which use the ok hauls.
# 3. Outputs to outputs/h1_measured_weight_check/: summary.csv, h1_metrics.csv, per_haul.csv, country_year_blocks.csv,
#    figure_S_measured_vs_modelled.png.
#
# Run from the repo root (B2): EEOS_OUTPUT_DIR=outputs/variants/B2 Rscript pipeline/run_h1_measured_weight_check.R
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr); library(ggplot2) })
for (f in c("h1_common.R", "datras_constants.R", "datras_hl_helpers.R", "datras_state_helpers.R",
            "datras_csv_import.R", "datras_hh_helpers.R")) source(file.path("pipeline", "R", f))

in_dir <- eeos_output_dir(".")
out <- file.path("outputs", "h1_measured_weight_check")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
X10_MAX <- 0.2; X100_MAX <- 0.05

pred <- readRDS(file.path(in_dir, "haul_eeos_predictions.rds"))
if (!"B_obs_source" %in% names(pred) || !all(pred$B_obs_source == "inhouse"))
  stop("Expected a B2 run (in-house B_obs) in ", in_dir, "; set EEOS_OUTPUT_DIR=outputs/variants/B2")

# ---- S/N/E taxa per haul (same alignment, row filters and LW lookup as B2) -- from measured_bobs_sensitivity.R ----
al <- suppressMessages(load_aligned_hl("."))
lw <- read_csv("outputs/fishbase_lw_lookup_v3.csv", show_col_types = FALSE)
bins <- add_lw_mass_to_bins(clean_hl_raw(al$hl), lw) %>% filter(haul_key %in% pred$haul_key)
sne_taxa <- bins %>% distinct(haul_key, AphiaID)
haul_info <- al$hl %>% filter(haul_key %in% pred$haul_key) %>% distinct(haul_key, Country, Year, DataType, HaulDur)
stopifnot(!anyDuplicated(haul_info$haul_key), nrow(haul_info) == nrow(pred))
chk <- bins %>% group_by(haul_key) %>% summarise(B = sum(NumberAtLength * mass_g), .groups = "drop") %>%
  inner_join(pred %>% select(haul_key, B_obs), by = "haul_key")
stopifnot(nrow(chk) == nrow(pred), max(abs(chk$B / chk$B_obs - 1)) < 1e-8)   # bins reproduce B2 B_obs

# ---- raw HL weights ------------------------------------------------------------------------------------------------
csv <- list.files(".", pattern = "^Unaggregated trawl and biological information.*\\.csv$",
                  recursive = TRUE, full.names = TRUE)[1]
stopifnot(!is.na(csv), grepl("2026-11-09", csv))
hl <- read_ices_csv_blocks(csv)$HL %>%
  mutate(haul_key = paste("NS-IBTS", Year, Quarter, Country, Platform, HaulNumber, sep = "_"),
         AphiaID = as.integer(AphiaID)) %>%
  semi_join(sne_taxa, by = c("haul_key", "AphiaID"))
stopifnot(n_distinct(paste(hl$haul_key, hl$AphiaID)) == nrow(sne_taxa))

# ---- 1. B_meas ------------------------------------------------------------------------------------------------------
cat_key <- c("haul_key", "AphiaID", "SpeciesCategory")
# weights repeat on every length row; within one sex they are constant (checked), so one weight per sex
sex_w <- hl %>% group_by(across(all_of(c(cat_key, "SpeciesSex")))) %>%
  summarise(n_w = n_distinct(SpeciesCategoryWeight), w = first(SpeciesCategoryWeight), .groups = "drop")
stopifnot(all(sex_w$n_w == 1))
cats <- sex_w %>% group_by(across(all_of(cat_key))) %>%
  summarise(valid = all(!is.na(w) & w > 0),           # NA / -9 / -900 / 0 -> invalid
            sex_split = n_distinct(w) > 1,            # different weights per sex -> sum one per sex
            w_raw = if (n_distinct(w) == 1) first(w) else sum(w), .groups = "drop") %>%
  left_join(haul_info, by = "haul_key") %>%
  mutate(w_g = ifelse(valid, ifelse(DataType == "C", w_raw * HaulDur / 60, w_raw), NA_real_))
cat(sprintf("Category records: %d; valid %.1f%%; summed across sexes: %d\n",
            nrow(cats), 100 * mean(cats$valid), sum(cats$sex_split & cats$valid)))

hm <- cats %>% group_by(haul_key) %>%
  summarise(complete = all(valid), B_meas = if (all(valid)) sum(w_g) else NA_real_, .groups = "drop")
h <- pred %>% select(haul_key, year, stat_rec, B_obs, B_pred) %>%
  left_join(haul_info %>% select(haul_key, Country, DataType), by = "haul_key") %>%
  left_join(hm, by = "haul_key") %>% mutate(ratio = B_meas / B_obs)
stopifnot(nrow(h) == nrow(pred), !anyNA(h$complete))

# ---- 2. Unit flags per country-year ---------------------------------------------------------------------------------
cy <- h %>% filter(complete) %>% group_by(Country, year) %>%
  summarise(complete_hauls = n(), median_ratio = median(ratio), .groups = "drop") %>%
  mutate(unit_flag = case_when(median_ratio < X100_MAX ~ "x100", median_ratio < X10_MAX ~ "x10", TRUE ~ "ok"))
write_csv(cy, file.path(out, "country_year_blocks.csv"))
h <- h %>% left_join(cy %>% select(Country, year, unit_flag), by = c("Country", "year"))
write_csv(h, file.path(out, "per_haul.csv"))

# ---- 3a. summary.csv ------------------------------------------------------------------------------------------------
row <- function(item, value, detail = NA_character_) tibble(item = item, value = value, detail = detail)
cmp <- h %>% filter(complete)
ok <- cmp %>% filter(unit_flag == "ok")
by_cty <- h %>% group_by(Country) %>% summarise(n = n(), n_c = sum(complete), .groups = "drop")
blk <- function(flag) {
  b <- cy %>% filter(unit_flag == flag)
  yrs <- b %>% group_by(Country) %>% summarise(y = paste(year, collapse = ","), .groups = "drop")
  row(sprintf("hauls in %s blocks", flag), sum(b$complete_hauls),
      sprintf("%d country-years; %s", nrow(b), paste0(yrs$Country, " ", yrs$y, collapse = "; ")))
}
summary_tbl <- bind_rows(
  row("input run", NA, sub(paste0("^", normalizePath("."), "/"), "", in_dir)),
  row("hauls in H1", nrow(h)),
  row("hauls with complete measured weight (n)", nrow(cmp)),
  row("hauls with complete measured weight (%)", 100 * nrow(cmp) / nrow(h)),
  bind_rows(lapply(seq_len(nrow(by_cty)), function(i)
    row(sprintf("complete %% %s", by_cty$Country[i]), 100 * by_cty$n_c[i] / by_cty$n[i],
        sprintf("%d of %d", by_cty$n_c[i], by_cty$n[i])))),
  blk("x10"), blk("x100"),
  row("ok hauls", nrow(ok)),
  row("ok: median B_meas/B_obs", median(ok$ratio)),
  row("ok: 5% B_meas/B_obs", unname(quantile(ok$ratio, 0.05))),
  row("ok: 95% B_meas/B_obs", unname(quantile(ok$ratio, 0.95))),
  row("ok: Pearson r2 ln B_meas vs ln B_obs", cor(log(ok$B_meas), log(ok$B_obs))^2))
write_csv(summary_tbl, file.path(out, "summary.csv"))

# ---- 3b. h1_metrics.csv (ok hauls) ----------------------------------------------------------------------------------
h1m <- function(obs, prd, label) {
  lo <- log(obs); lp <- log(prd)
  tibble(B_obs_used = label, n_hauls = length(obs), log_r2_1to1 = log_r2(lo, lp), pearson_r2 = cor(lo, lp)^2,
         mean_log_bias = mean(lo - lp), median_B_pred_over_B_obs = median(prd / obs))
}
metrics <- bind_rows(h1m(ok$B_meas, ok$B_pred, "B_meas (measured catch weight)"),
                     h1m(ok$B_obs, ok$B_pred, "B_obs (B2 in-house), same hauls"))
write_csv(metrics, file.path(out, "h1_metrics.csv"))

# ---- 3c. Figure -----------------------------------------------------------------------------------------------------
cols <- c(ok = "#4269d0", x10 = "#efb118", x100 = "#ff725c")
lab <- c(ok = sprintf("ok (n = %s)", format(sum(cmp$unit_flag == "ok"), big.mark = ",")),
         x10 = sprintf("x10 block (n = %s)", format(sum(cmp$unit_flag == "x10"), big.mark = ",")),
         x100 = sprintf("x100 block (n = %s)", format(sum(cmp$unit_flag == "x100"), big.mark = ",")))
fd <- cmp %>% mutate(unit_flag = factor(unit_flag, levels = names(cols)))
pa <- ggplot(fd, aes(log10(B_obs), log10(B_meas), colour = unit_flag)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey30", linewidth = 0.4) +
  geom_point(size = 0.7, alpha = 0.5, stroke = 0) +
  scale_colour_manual(values = cols, labels = lab, name = NULL, drop = FALSE) +
  coord_equal() +
  labs(tag = "a", x = expression(log[10]~B[obs]~"(g, modelled from lengths)"),
       y = expression(log[10]~B[meas]~"(g, measured catch weight)")) +
  guides(colour = "none")   # one shared legend (panel b)
pb <- ggplot(fd, aes(log10(ratio), fill = unit_flag)) +
  geom_histogram(binwidth = 0.025, boundary = 0, position = "stack") +
  geom_vline(xintercept = c(0, -1, -2), linetype = "dashed", colour = "grey30", linewidth = 0.4) +
  scale_fill_manual(values = cols, labels = lab, name = NULL, drop = FALSE) +
  labs(tag = "b", x = expression(log[10](B[meas]/B[obs])), y = "Hauls")
th <- theme_classic(base_size = 10) + theme(legend.position = "bottom")
ggsave(file.path(out, "figure_S_measured_vs_modelled.png"),
       patchwork::wrap_plots(pa + th, pb + th, ncol = 2) + patchwork::plot_layout(guides = "collect") &
         theme(legend.position = "bottom"), width = 10, height = 5.2, dpi = 300)

options(width = 200)
print(as.data.frame(summary_tbl), digits = 4)
print(as.data.frame(metrics), digits = 4)
