# Sensitivity: B_obs = DATRAS measured catch weight (SpeciesCategoryWeight = CatCatchWgt, g) vs B2 (in-house B_obs),
# on the same hauls. H1 + primary CAR model only, no robustness. No pipeline code changed.
#
# 1. Measured B_obs per haul from the 9 Nov 2026 HL records, restricted to the B2 H1 hauls (effort-aligned, exactly
#    30 min) and, within each haul, to the fish taxa that enter S/N/E (taxa present in the cleaned HL bins):
#    - one weight per haul x AphiaID x SpeciesCategory (this export's name for CatIdentifier); weights repeat on every
#      sex and length row, so they are never summed across those rows;
#    - DataType C: x HaulDur/60 (per hour -> per haul), as for counts;
#    - B_obs_measured = sum over the haul's taxa and categories (g);
#    - complete hauls only: every S/N/E taxon in the haul has valid weights in all its categories (not NA, not -9, > 0).
# 2. Units: country-year blocks with median(measured / in-house) < 0.05 are flagged (documented x100 problem) and
#    excluded from the main run.
# 3. H1 + primary CAR with B_obs_measured, H2/H3 data rebuilt with the live panel functions (>= 10 hauls per
#    rectangle re-applied); B2 in-house B_obs on exactly the same hauls as the matched comparison.
# Run from the repo root: Rscript audit/scripts/measured_bobs_sensitivity.R
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr) })
source("audit/scripts/audit_refit_helpers.R")
for (f in c("datras_constants.R", "datras_hl_helpers.R", "datras_state_helpers.R",
            "datras_csv_import.R", "datras_hh_helpers.R")) source(file.path("pipeline", "R", f))
B2 <- "outputs/variants/B2"
out <- "outputs/variants/B_measured"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
say <- function(...) cat(sprintf(...), "\n", sep = "")
log_lines <- character(0)
note <- function(...) { s <- sprintf(...); log_lines <<- c(log_lines, s); cat(s, "\n", sep = "") }

pred <- readRDS(file.path(B2, "haul_eeos_predictions.rds"))
stopifnot(all(pred$B_obs_source == "inhouse"))

# ---- S/N/E taxa per haul (same alignment, row filters and LW lookup as B2) ----------------------------------
al <- suppressMessages(load_aligned_hl("."))
lw <- read_csv("outputs/fishbase_lw_lookup_v3.csv", show_col_types = FALSE)
bins <- add_lw_mass_to_bins(clean_hl_raw(al$hl), lw) %>% filter(haul_key %in% pred$haul_key)
sne_taxa <- bins %>% distinct(haul_key, AphiaID)
haul_info <- al$hl %>% filter(haul_key %in% pred$haul_key) %>% distinct(haul_key, Country, Year, DataType, HaulDur)
stopifnot(!anyDuplicated(haul_info$haul_key), nrow(haul_info) == nrow(pred))
# in-house check: bins reproduce B2 B_obs
chk <- bins %>% group_by(haul_key) %>% summarise(B = sum(NumberAtLength * mass_g), .groups = "drop") %>%
  inner_join(pred %>% select(haul_key, B_obs), by = "haul_key")
stopifnot(nrow(chk) == nrow(pred), max(abs(chk$B / chk$B_obs - 1)) < 1e-8)

# ---- raw HL weights ----------------------------------------------------------------------------------------
csv <- list.files(".", pattern = "^Unaggregated trawl and biological information.*\\.csv$",
                  recursive = TRUE, full.names = TRUE)[1]
stopifnot(!is.na(csv), grepl("2026-11-09", csv))
hl <- read_ices_csv_blocks(csv)$HL %>%
  mutate(haul_key = paste("NS-IBTS", Year, Quarter, Country, Platform, HaulNumber, sep = "_"),
         AphiaID = as.integer(AphiaID)) %>%
  semi_join(sne_taxa, by = c("haul_key", "AphiaID"))
stopifnot(n_distinct(paste(hl$haul_key, hl$AphiaID)) == nrow(sne_taxa))

# One weight per haul x taxon x category: check it is constant across sex and length rows
cat_key <- c("haul_key", "AphiaID", "SpeciesCategory")
wv <- hl %>% group_by(across(all_of(cat_key))) %>%
  summarise(n_w = n_distinct(SpeciesCategoryWeight), n_sex = n_distinct(SpeciesSex), .groups = "drop")
note("Category keys (haul x taxon x SpeciesCategory) on S/N/E taxa: %d; sex-split: %d; with >1 distinct weight: %d",
     nrow(wv), sum(wv$n_sex > 1), sum(wv$n_w > 1))
multi_w <- wv %>% filter(n_w > 1)
write_csv(hl %>% semi_join(multi_w, by = cat_key) %>%
            distinct(haul_key, AphiaID, Species, SpeciesCategory, SpeciesSex, SpeciesCategoryWeight),
          file.path(out, "category_keys_with_multiple_weights.csv"))

cats <- hl %>% group_by(across(all_of(cat_key))) %>%
  summarise(w_raw = first(SpeciesCategoryWeight), n_w = n_distinct(SpeciesCategoryWeight), .groups = "drop") %>%
  left_join(haul_info, by = "haul_key") %>%
  mutate(valid = !is.na(w_raw) & w_raw > 0 & n_w == 1,   # -9 / -900 / 0 / NA / ambiguous -> invalid
         w_g = ifelse(valid, ifelse(DataType == "C", w_raw * HaulDur / 60, w_raw), NA_real_))
note("Category records: %d; valid: %.1f%% (NA %d, <= 0 %d, ambiguous %d)", nrow(cats), 100 * mean(cats$valid),
     sum(is.na(cats$w_raw)), sum(!is.na(cats$w_raw) & cats$w_raw <= 0), sum(cats$n_w > 1))

hm <- cats %>% group_by(haul_key) %>%
  summarise(n_taxa = n_distinct(AphiaID), n_cat = n(), n_cat_valid = sum(valid),
            only_ambiguous = !all(valid) && all(valid | n_w > 1),
            complete = all(valid), B_obs_measured = if (all(valid)) sum(w_g) else NA_real_, .groups = "drop")
stopifnot(nrow(hm) == nrow(pred))
h <- pred %>% select(haul_key, year, stat_rec, B_obs_inhouse = B_obs, B_pred) %>%
  left_join(haul_info %>% select(haul_key, Country, DataType), by = "haul_key") %>%
  left_join(hm, by = "haul_key") %>% mutate(ratio = B_obs_measured / B_obs_inhouse)

note("Hauls incomplete: %d of %d; of which incomplete only because of sex rows with different weights: %d",
     sum(!h$complete), nrow(h), sum(h$only_ambiguous))
ex <- hl %>% semi_join(multi_w, by = cat_key) %>% count(SpeciesSex) 
note("Sex codes on multi-weight keys: %s", paste(ex$SpeciesSex, ex$n, sep = "=", collapse = ", "))

# ---- 2. Units: flag country-year blocks ---------------------------------------------------------------------
cy <- h %>% filter(complete) %>% group_by(Country, Year = year) %>%
  summarise(complete_hauls = n(), median_ratio = median(ratio), share_lt_0.05 = mean(ratio < 0.05),
            .groups = "drop") %>% mutate(flagged = median_ratio < 0.05)
write_csv(cy, file.path(out, "units_country_year_blocks.csv"))
flag_blocks <- cy %>% filter(flagged)
fb_sum <- flag_blocks %>% group_by(Country) %>%
  summarise(years = paste(Year, collapse = ","), n_years = n(), complete_hauls = sum(complete_hauls),
            median_ratio = median(median_ratio), .groups = "drop")
write_csv(fb_sum, file.path(out, "units_flagged_blocks.csv"))
h <- h %>% left_join(flag_blocks %>% select(Country, Year, flagged), by = c("Country", "year" = "Year")) %>%
  mutate(flagged = coalesce(flagged, FALSE),
         status = case_when(!complete ~ "lost: incomplete weights",
                            flagged ~ "lost: flagged x100 block",
                            TRUE ~ "kept"))
write_csv(h, file.path(out, "per_haul_measured_bobs.csv"))

# ---- 3. H1 + primary CAR -------------------------------------------------------------------------------------
kept <- h %>% filter(status == "kept")
p_meas <- pred %>% filter(haul_key %in% kept$haul_key) %>%
  mutate(B_obs = kept$B_obs_measured[match(haul_key, kept$haul_key)])
p_b2m <- pred %>% filter(haul_key %in% kept$haul_key)
cr <- readRDS(file.path(B2, "h2_couce_rectangle_effort.rds"))
cyr <- readRDS(file.path(B2, "h2_couce_year_effort.rds"))
adj_full <- readRDS(file.path(B2, "h2h3_car_adjacency.rds"))$adjMatrix
run <- function(p, label) {
  p <- audit_recompute_residuals(p)
  dat <- audit_build_h2h3_data(p, cr, cyr)
  s <- audit_fit_primary_car(dat, "abs_residual", adj_full)
  list(h1 = audit_h1_metrics(p) %>% mutate(set = label, .before = 1),
       slopes = s %>% mutate(set = label, .before = 1), dat = dat,
       n_rect = attr(s, "n_rect"), rho = attr(s, "rho"))
}
# guard: the audit rebuild reproduces the B2 primary sample and slopes
r_b2 <- run(pred, "B2, all hauls")
b2_sl <- read_csv(file.path(B2, "phase_v2_fp_slopes_by_phase.csv"), show_col_types = FALSE) %>% filter(model_id == "wb_car_v2")
stopifnot(nrow(r_b2$dat) == 8938, r_b2$n_rect == 158,
          max(abs(sort(r_b2$slopes$slope) - sort(b2_sl$fp_slope))) < 1e-6)
r_m <- run(p_meas, "Measured B_obs")
r_i <- run(p_b2m, "B2 in-house B_obs, same hauls")
stopifnot(identical(sort(r_m$dat$haul_key), sort(r_i$dat$haul_key)))
h23_keys <- r_m$dat$haul_key

# ---- 4. Report -------------------------------------------------------------------------------------------------
h23_b2 <- r_b2$dat$haul_key
by_country <- h %>% group_by(Country) %>%
  summarise(B2_H1_hauls = n(), lost_incomplete = sum(status == "lost: incomplete weights"),
            lost_flagged = sum(status == "lost: flagged x100 block"), H1_kept = sum(status == "kept"),
            B2_H2H3_hauls = sum(haul_key %in% h23_b2), H2H3_kept = sum(haul_key %in% h23_keys), .groups = "drop") %>%
  mutate(pct_H1_kept = 100 * H1_kept / B2_H1_hauls, pct_H2H3_kept = 100 * H2H3_kept / B2_H2H3_hauls)
tot <- by_country %>% summarise(Country = "All", across(c(B2_H1_hauls, lost_incomplete, lost_flagged, H1_kept,
                                                         B2_H2H3_hauls, H2H3_kept), sum)) %>%
  mutate(pct_H1_kept = 100 * H1_kept / B2_H1_hauls, pct_H2H3_kept = 100 * H2H3_kept / B2_H2H3_hauls)
by_country <- bind_rows(by_country, tot)
write_csv(by_country, file.path(out, "sample_by_country.csv"))
rects <- tibble(set = c("B2 all", "Measured / matched"),
                H1_rectangles = c(n_distinct(pred$stat_rec), n_distinct(p_meas$stat_rec)),
                H2H3_rectangles = c(r_b2$n_rect, r_m$n_rect), H2H3_hauls = c(nrow(r_b2$dat), nrow(r_m$dat)),
                rho = c(r_b2$rho, r_m$rho))
write_csv(rects, file.path(out, "sample_rectangles.csv"))

h1 <- bind_rows(r_b2$h1, r_i$h1, r_m$h1)
write_csv(h1, file.path(out, "h1_metrics.csv"))
sl <- bind_rows(r_b2$slopes, r_i$slopes, r_m$slopes)
write_csv(sl, file.path(out, "car_slopes.csv"))
cmp <- r_i$slopes %>% select(component, phase, slope_b2 = slope, se_b2 = se, p_bonf_b2 = p_bonf) %>%
  inner_join(r_m$slopes %>% select(component, phase, slope_meas = slope, se_meas = se, p_bonf_meas = p_bonf),
             by = c("component", "phase")) %>%
  mutate(sig_b2 = p_bonf_b2 < 0.05, sig_meas = p_bonf_meas < 0.05, sig_differs = sig_b2 != sig_meas,
         sign_differs = sign(slope_b2) != sign(slope_meas))
write_csv(cmp, file.path(out, "car_slopes_measured_vs_b2_same_hauls.csv"))

rq <- function(x) tibble(hauls = length(x), median = median(x), p05 = quantile(x, .05), p95 = quantile(x, .95))
ratios <- bind_rows(
  rq(h$ratio[h$complete]) %>% mutate(set = "all complete hauls (incl. flagged blocks)", .before = 1),
  rq(kept$ratio) %>% mutate(set = "kept hauls (main run)", .before = 1),
  rq(h$ratio[h$status == "lost: flagged x100 block"]) %>% mutate(set = "flagged blocks only", .before = 1))
write_csv(ratios, file.path(out, "ratio_measured_over_inhouse.csv"))
writeLines(log_lines, file.path(out, "run_log.txt"))
options(width = 220)
print(as.data.frame(fb_sum)); print(as.data.frame(by_country), digits = 4); print(rects)
print(as.data.frame(h1), digits = 4); print(as.data.frame(cmp), digits = 3); print(as.data.frame(ratios), digits = 4)

# ---- Diagnostic: does ln(measured / in-house) track FP_between or FP_within? (H2/H3 hauls, by phase) -----------
dg <- r_m$dat %>% mutate(stat_rec = as.character(stat_rec)) %>% select(haul_key, stat_rec, phase_v2, FP_between, FP_within, abs_res_meas = abs_residual, res_meas = residual) %>%
  inner_join(r_i$dat %>% select(haul_key, abs_res_b2 = abs_residual), by = "haul_key") %>%
  inner_join(h %>% select(haul_key, Country, ratio), by = "haul_key") %>% mutate(ln_ratio = log(ratio))
diag <- dg %>% group_by(phase_v2) %>%
  summarise(hauls = n(), rectangles = n_distinct(stat_rec), median_ratio = median(ratio),
            cor_lnratio_FPbetween = cor(ln_ratio, FP_between), cor_lnratio_FPwithin = cor(ln_ratio, FP_within),
            share_negative_residual_meas = mean(res_meas < 0),
            countries = paste(names(sort(table(Country), decreasing = TRUE)), collapse = ","), .groups = "drop")
write_csv(diag, file.path(out, "diagnostic_ratio_vs_fp_by_phase.csv"))
cty <- dg %>% filter(phase_v2 == "2008-2015") %>% group_by(Country) %>%
  summarise(hauls = n(), median_ratio = median(ratio), mean_FP_between = mean(FP_between), .groups = "drop")
write_csv(cty, file.path(out, "diagnostic_2008_2015_by_country.csv"))
print(as.data.frame(diag), digits = 3); print(as.data.frame(cty), digits = 3)

# ---- Supplementary (not in the brief): also exclude x10 blocks ------------------------------------------------
# Country-years with 0.05 <= median ratio < 0.2 (NO 2010, 2011, 2014, 2015 at ~0.095: the documented Norwegian
# "one tenth" catch weights, ICES 2023 A7.1). The < 0.05 threshold does not catch them.
x10 <- cy %>% filter(!flagged, median_ratio < 0.2)
write_csv(x10, file.path(out, "supp_x10_blocks.csv"))
kept2 <- kept %>% anti_join(x10 %>% select(Country, Year), by = c("Country", "year" = "Year"))
r_m2 <- run(pred %>% filter(haul_key %in% kept2$haul_key) %>%
              mutate(B_obs = kept2$B_obs_measured[match(haul_key, kept2$haul_key)]), "Measured B_obs, excl. x10 blocks")
r_i2 <- run(pred %>% filter(haul_key %in% kept2$haul_key), "B2 in-house B_obs, same hauls (excl. x10 blocks)")
stopifnot(identical(sort(r_m2$dat$haul_key), sort(r_i2$dat$haul_key)))
h1s <- bind_rows(r_i2$h1, r_m2$h1) %>% mutate(H2H3_hauls = nrow(r_m2$dat), H2H3_rect = r_m2$n_rect)
write_csv(h1s, file.path(out, "supp_excl_x10_h1_metrics.csv"))
cmp2 <- r_i2$slopes %>% select(component, phase, slope_b2 = slope, se_b2 = se, p_bonf_b2 = p_bonf) %>%
  inner_join(r_m2$slopes %>% select(component, phase, slope_meas = slope, se_meas = se, p_bonf_meas = p_bonf),
             by = c("component", "phase")) %>%
  mutate(sig_b2 = p_bonf_b2 < 0.05, sig_meas = p_bonf_meas < 0.05, sig_differs = sig_b2 != sig_meas,
         sign_differs = sign(slope_b2) != sign(slope_meas))
write_csv(cmp2, file.path(out, "supp_excl_x10_car_slopes.csv"))
print(as.data.frame(x10)); print(as.data.frame(h1s), digits = 4); print(as.data.frame(cmp2), digits = 3)
print(rq(kept2$ratio))
