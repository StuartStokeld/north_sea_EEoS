# Report only: taxa on genus- / family-level LW fallback coefficients in fishbase_lw_lookup_v3.csv, and their share
# of individuals (and B2 biomass) in the B2 H1 hauls. Same bins as E and B2 B_obs (raw counts, midpoints, DataType
# conversion). Run from the repo root: Rscript audit/scripts/lw_fallback_share.R [outputs/variants/B2]
suppressPackageStartupMessages({ library(dplyr); library(readr) })
for (f in c("h1_common.R", "datras_constants.R", "datras_hl_helpers.R", "datras_state_helpers.R",
            "datras_csv_import.R", "datras_hh_helpers.R")) source(file.path("pipeline", "R", f))
args <- commandArgs(trailingOnly = TRUE)
B2 <- if (length(args)) args[1] else "outputs/variants/B2"
out <- "audit/outputs/lw_fallback"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

lw <- read_csv("outputs/fishbase_lw_lookup_v3.csv", show_col_types = FALSE)
pred <- readRDS(file.path(B2, "haul_eeos_predictions.rds"))
h23 <- readRDS(file.path(B2, "phase_v2_reporting_model_objects.rds"))$data
al <- suppressMessages(load_aligned_hl("."))
bins <- add_lw_mass_to_bins(clean_hl_raw(al$hl), lw) %>% filter(haul_key %in% pred$haul_key)
stopifnot(all(bins$AphiaID %in% lw$aphia_id))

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
options(width = 200)
print(as.data.frame(s_group), digits = 4); print(as.data.frame(s_level), digits = 4)
print(as.data.frame(by_taxon %>% filter(group != "species-level (direct record)") %>%
  select(accepted_name, worms_rank, fallback_level, individuals, hauls, share_individuals, share_biomass)), digits = 3)
