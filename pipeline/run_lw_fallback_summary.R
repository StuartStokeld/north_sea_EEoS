# Length-weight table summary (report only; changes no pipeline output). For the lookup in use
# (outputs/fishbase_lw_lookup_v3.csv, or v2 with EEOS_LW_LOOKUP=v2) and the H1 hauls:
#   1. taxa on genus- / family-level fallback coefficients, and their share of individuals and of B_obs
#      (all H1 hauls; individuals also for the H2/H3 hauls);
#   2. length-type mismatches (audit finding F-A11): SL / FL / untyped / "other" records applied to DATRAS total
#      lengths, with their share of individuals and biomass and the largest share of any one haul's biomass;
#   3. taxa with b outside 2.5-3.5.
# Same bins as E and B_obs (raw counts, ICES midpoints, DataType conversion), via the pipeline helpers.
#
# Inputs: shared effort-aligned HL/HH RDS and LW lookup (outputs/), and from eeos_output_dir() (EEOS_OUTPUT_DIR;
# unset = outputs/) haul_eeos_predictions.rds and phase_v2_reporting_model_objects.rds.
# Outputs: <eeos_output_dir()>/lw_fallback/ lw_fallback_by_taxon.csv, lw_fallback_summary.csv,
#   lw_length_type_mismatch.csv, lw_length_type_mismatch_summary.csv, lw_b_outside_2.5_3.5.csv.
#
# Run from the repo root after the H1 and H2/H3 scripts: Rscript pipeline/run_lw_fallback_summary.R
suppressPackageStartupMessages({ library(dplyr); library(readr) })
for (f in c("h1_common.R", "datras_constants.R", "datras_hl_helpers.R", "datras_state_helpers.R",
            "datras_csv_import.R", "datras_hh_helpers.R")) source(file.path("pipeline", "R", f))

in_dir <- eeos_output_dir(".")
out <- file.path(in_dir, "lw_fallback")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
lookup <- Sys.getenv("EEOS_LW_LOOKUP", "v3")
lw_path <- file.path("outputs", sprintf("fishbase_lw_lookup_%s.csv", lookup))

lw <- read_csv(lw_path, show_col_types = FALSE)
pred <- readRDS(file.path(in_dir, "haul_eeos_predictions.rds"))
h23 <- readRDS(file.path(in_dir, "phase_v2_reporting_model_objects.rds"))$data
al <- suppressMessages(load_aligned_hl("."))
bins <- add_lw_mass_to_bins(clean_hl_raw(al$hl), lw) %>% filter(haul_key %in% pred$haul_key)
stopifnot(all(bins$AphiaID %in% lw$aphia_id))
tot_n <- sum(bins$NumberAtLength); tot_b <- sum(bins$NumberAtLength * bins$mass_g)

# ---- 1. Fallback coefficients --------------------------------------------------------------------------------------
grp <- function(level) case_when(
  level %in% c("genus_mean", "genus_mean_fishbase") ~ "genus fallback",
  level %in% c("family_mean", "family_mean_fishbase") ~ "family fallback",
  TRUE ~ "species-level (direct record)")

by_taxon <- bins %>% group_by(aphia_id = AphiaID) %>%
  summarise(individuals = sum(NumberAtLength), biomass_g = sum(NumberAtLength * mass_g),
            hauls = n_distinct(haul_key),
            individuals_h23 = sum(NumberAtLength[haul_key %in% h23$haul_key]), .groups = "drop") %>%
  right_join(lw %>% select(aphia_id, accepted_name, worms_rank, fallback_level, genus_key, family_key, a_final, b_final),
             by = "aphia_id") %>%
  mutate(across(c(individuals, biomass_g, hauls, individuals_h23), ~ coalesce(.x, 0)),
         group = grp(fallback_level),
         share_individuals = individuals / sum(individuals), share_biomass = biomass_g / sum(biomass_g)) %>%
  arrange(group, desc(individuals))
write_csv(by_taxon, file.path(out, "lw_fallback_by_taxon.csv"))

summ <- function(df, by) df %>% group_by(across(all_of(by))) %>%
  summarise(taxa_in_lookup = n(), taxa_in_B2_hauls = sum(individuals > 0),
            individuals = sum(individuals), share_individuals = sum(share_individuals),
            share_biomass = sum(share_biomass),
            share_individuals_h23 = sum(individuals_h23) / sum(by_taxon$individuals_h23), .groups = "drop")
s_group <- summ(by_taxon, "group")
s_level <- summ(by_taxon, c("group", "fallback_level"))
write_csv(s_level, file.path(out, "lw_fallback_summary.csv"))

# ---- 2. Length-type mismatches (F-A11) ----------------------------------------------------------------------------
mismatch_levels <- c("SL_needs_conversion", "FL_needs_conversion", "type_unknown", "other_review")
mm <- lw %>% filter(fallback_level %in% mismatch_levels)
mm_taxa <- bins %>% filter(AphiaID %in% mm$aphia_id) %>% group_by(aphia_id = AphiaID) %>%
  summarise(individuals = sum(NumberAtLength), biomass_g = sum(NumberAtLength * mass_g),
            hauls = n_distinct(haul_key), .groups = "drop") %>%
  right_join(mm %>% select(aphia_id, accepted_name, fallback_level, Type, a_final, b_final), by = "aphia_id") %>%
  mutate(across(c(individuals, biomass_g, hauls), ~ coalesce(.x, 0)),
         share_individuals = individuals / tot_n, share_biomass = biomass_g / tot_b) %>%
  arrange(desc(biomass_g))
write_csv(mm_taxa, file.path(out, "lw_length_type_mismatch.csv"))
haul_share <- bins %>% group_by(haul_key) %>%
  summarise(f = sum((NumberAtLength * mass_g)[AphiaID %in% mm$aphia_id]) / sum(NumberAtLength * mass_g),
            .groups = "drop")
mm_tot <- tibble(entries = nrow(mm), share_individuals = sum(mm_taxa$individuals) / tot_n,
                 share_biomass = sum(mm_taxa$biomass_g) / tot_b,
                 hauls_with_any = n_distinct(bins$haul_key[bins$AphiaID %in% mm$aphia_id]),
                 max_share_of_one_haul_biomass = max(haul_share$f))
write_csv(mm_tot, file.path(out, "lw_length_type_mismatch_summary.csv"))

# ---- 3. b outside 2.5-3.5 ---------------------------------------------------------------------------------------
b_out <- by_taxon %>% filter(is.finite(b_final), b_final < 2.5 | b_final > 3.5) %>%
  select(aphia_id, accepted_name, worms_rank, fallback_level, a_final, b_final, individuals, hauls) %>%
  arrange(desc(b_final))
write_csv(b_out, file.path(out, "lw_b_outside_2.5_3.5.csv"))

# ---- Print ------------------------------------------------------------------------------------------------------
options(width = 200)
cat("Lookup:", lw_path, "| H1 hauls:", nrow(pred), "\n\n")
print(as.data.frame(s_group), digits = 4); cat("\n"); print(as.data.frame(s_level), digits = 4); cat("\n")
print(as.data.frame(mm_tot), digits = 4); cat("\n")
print(as.data.frame(mm_taxa %>% select(accepted_name, fallback_level, Type, individuals, hauls, share_individuals,
                                       share_biomass)), digits = 3); cat("\n")
print(as.data.frame(b_out), digits = 3)
cat("Saved:", out, "\n")
