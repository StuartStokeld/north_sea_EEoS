# Lookup diagnostic (Branch B): v3 vs v2 LW lookup effect on E, m_min and E/m_min per haul,
# for the kept 30-min hauls that FishGlob also has (B1 haul set). Pipeline helpers, no model fits.
# Run from the repo root: Rscript audit/scripts/lookup_diagnostic.R
# Writes to the scratch folder D; the summaries are kept as audit/outputs/branch_b/lookup_diag_*.csv
# (see lookup_diagnostic.md). The B_pred ratio needs the two EEoS runs under EEOS_LW_LOOKUP=v2/v3.
suppressPackageStartupMessages({ library(dplyr); library(readr) })
for (f in c("h1_common.R", "datras_constants.R", "datras_hl_helpers.R", "datras_state_helpers.R",
            "datras_csv_import.R", "datras_hh_helpers.R", "h1_join_helpers.R", "h2_common.R")) {
  source(file.path("pipeline", "R", f))
}
D <- "audit/local_handoff/diag_lookup"
al <- suppressMessages(load_aligned_hl("."))   # 9 Nov HL + HH, exactly 30 min, DataType conversion
fg <- build_fishglob_haul_table("FishGlob_data/outputs/Cleaned_data/NS-IBTS_clean.RData")
lk <- list(v2 = read_csv("outputs/fishbase_lw_lookup_v2.csv", show_col_types = FALSE),
           v3 = read_csv("outputs/fishbase_lw_lookup_v3.csv", show_col_types = FALSE))
sp_names <- bind_rows(lk$v3 %>% select(aphia_id, accepted_name), lk$v2 %>% select(aphia_id, accepted_name)) %>%
  distinct(aphia_id, .keep_all = TRUE)

per_lookup <- function(v) {
  bins <- add_lw_mass_to_bins(clean_hl_raw(al$hl), lk[[v]])          # same pool rule as the pipeline
  st <- aggregate_haul_state_from_bins(bins) %>% filter_valid_haul_state() %>% normalize_haul_E()
  mmin_sp <- bins %>% group_by(haul_key) %>% slice_min(mass_g, n = 1, with_ties = FALSE) %>%
    ungroup() %>% select(haul_key, mmin_aphia = AphiaID)
  st %>% left_join(mmin_sp, by = "haul_key") %>%
    transmute(haul_key, S, N, E_raw, m_min, E_norm = E, E_raw_over_mmin = E_raw / m_min, mmin_aphia)
}
x <- inner_join(per_lookup("v2"), per_lookup("v3"), by = "haul_key", suffix = c("_v2", "_v3")) %>%
  filter(haul_key %in% fg$join_key)
cat("Hauls (kept 30 min, valid under both lookups, in FishGlob):", nrow(x), "\n")

ratio_summary <- function(r, label) tibble(
  quantity = label, median = median(r), p05 = unname(quantile(r, 0.05)), p95 = unname(quantile(r, 0.95)),
  share_0.95_1.05 = mean(r >= 0.95 & r <= 1.05), share_exactly_1 = mean(abs(r - 1) < 1e-12)
)
ratios <- bind_rows(
  ratio_summary(x$E_raw_v3 / x$E_raw_v2, "E_raw (sum n m^0.75)"),
  ratio_summary(x$m_min_v3 / x$m_min_v2, "m_min"),
  ratio_summary(x$E_norm_v3 / x$E_norm_v2, "E (EEoS input) = E_raw / m_min^0.75"),
  ratio_summary(x$E_raw_over_mmin_v3 / x$E_raw_over_mmin_v2, "E_raw / m_min"),
  ratio_summary(x$N_v3 / x$N_v2, "N"),
  ratio_summary(x$S_v3 / x$S_v2, "S")
)
write_csv(ratios, file.path(D, "ratios.csv"))
print(as.data.frame(ratios), digits = 4)

# m_min species
top <- function(v) x %>% count(aphia_id = .data[[paste0("mmin_aphia_", v)]], name = "hauls") %>%
  left_join(sp_names, by = "aphia_id") %>% arrange(desc(hauls)) %>% mutate(share = hauls / nrow(x)) %>% head(10)
top_v2 <- top("v2"); top_v3 <- top("v3")
write_csv(bind_rows(top_v2 %>% mutate(lookup = "v2"), top_v3 %>% mutate(lookup = "v3")), file.path(D, "mmin_species_top10.csv"))
cat("\nTop m_min species, v2:\n"); print(as.data.frame(top_v2), digits = 3)
cat("\nTop m_min species, v3:\n"); print(as.data.frame(top_v3), digits = 3)
sw <- x %>% filter(mmin_aphia_v2 != mmin_aphia_v3)
cat(sprintf("\nHauls switching m_min species: %d of %d (%.1f%%)\n", nrow(sw), nrow(x), 100 * nrow(sw) / nrow(x)))
sw_tab <- sw %>% count(mmin_aphia_v2, mmin_aphia_v3, name = "hauls") %>%
  left_join(sp_names %>% rename(mmin_aphia_v2 = aphia_id, from = accepted_name), by = "mmin_aphia_v2") %>%
  left_join(sp_names %>% rename(mmin_aphia_v3 = aphia_id, to = accepted_name), by = "mmin_aphia_v3") %>%
  arrange(desc(hauls))
write_csv(sw_tab, file.path(D, "mmin_species_switches.csv"))
print(as.data.frame(head(sw_tab %>% select(from, to, hauls), 10)))
cat(sprintf("Of the switches, hauls where the v3 m_min species was dropped under v2 (no v2 coefficients): %d\n",
            sum(!sw$mmin_aphia_v3 %in% lk$v2$aphia_id[is.finite(lk$v2$a_final)])))

# Structure vs FP: H2/H3 data (Branch A run; FP depends only on rectangle-year)
v2m <- readRDS("audit/local_handoff/runs/A/primary_model_v2.rds")$data
hd <- as.data.frame(v2m) %>% transmute(haul_key = fishglob_join_key(as.character(haul_id)), phase_v2, FP_between, FP_within)
y <- inner_join(x, hd, by = "haul_key") %>% mutate(lr = log(E_norm_v3 / E_norm_v2), lr_raw_mmin = log(E_raw_over_mmin_v3 / E_raw_over_mmin_v2))
cat("\nH2/H3 hauls joined:", nrow(y), "\n")
struct <- y %>% group_by(phase_v2) %>% summarise(
  hauls = n(),
  median_ln_ratio_E = median(lr), mean_ln_ratio_E = mean(lr),
  r_FPbetween = cor(lr, FP_between), rho_FPbetween = cor(lr, FP_between, method = "spearman"),
  p_FPbetween = cor.test(lr, FP_between)$p.value,
  r_FPwithin = cor(lr, FP_within), rho_FPwithin = cor(lr, FP_within, method = "spearman"),
  p_FPwithin = cor.test(lr, FP_within)$p.value,
  median_ln_ratio_Eraw_mmin = median(lr_raw_mmin),
  r_FPbetween_Eraw_mmin = cor(lr_raw_mmin, FP_between), r_FPwithin_Eraw_mmin = cor(lr_raw_mmin, FP_within),
  .groups = "drop")
write_csv(struct, file.path(D, "structure_by_phase.csv"))
print(as.data.frame(struct), digits = 3)
saveRDS(list(x = x, y = y), file.path(D, "diag_lookup.rds"))
