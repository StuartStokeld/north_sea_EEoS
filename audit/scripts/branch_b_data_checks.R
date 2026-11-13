# Branch B data checks (before any pipeline run): LW lookup v3 vs v2, April vs 9 Nov HL, and the GATE 1
# effort-alignment checks on the single 9 Nov download. Read-only with respect to the pipeline.
#
# Run from the repo root: Rscript audit/scripts/branch_b_data_checks.R <april_hl_rds>
# Writes audit/outputs/branch_b/*.csv and tables.md.

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})
for (f in c("h1_common.R", "datras_constants.R", "datras_hl_helpers.R", "datras_state_helpers.R",
            "datras_csv_import.R", "datras_hh_helpers.R", "h1_join_helpers.R", "h2_common.R")) {
  source(file.path("pipeline", "R", f))
}
args <- commandArgs(trailingOnly = TRUE)
path_april <- if (length(args)) args[1] else "audit/local_handoff/april/datras_hl_raw_april.rds"
out_dir <- "audit/outputs/branch_b"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
md <- character(0)
tab <- function(df, digits = 4) {
  df <- as.data.frame(df)
  for (j in seq_along(df)) {
    if (names(df)[j] == "aphia_id") df[[j]] <- format(as.integer(df[[j]]))
    else if (is.double(df[[j]])) df[[j]] <- signif(df[[j]], digits)
  }
  c(paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1, function(r) paste0("| ", paste(trimws(r), collapse = " | "), " |")), "")
}

v2 <- read_csv("outputs/fishbase_lw_lookup_v2.csv", show_col_types = FALSE)
v3 <- read_csv("outputs/fishbase_lw_lookup_v3.csv", show_col_types = FALSE)

# 1. The 53 taxa dropped at GATE B (F-B8)
dropped <- read_csv("audit/outputs/dropped_taxa/dropped_taxa.csv", show_col_types = FALSE) %>%
  select(aphia_id, worms_name, individuals, hauls)
res <- dropped %>%
  left_join(v3 %>% select(aphia_id, fallback_level, a_final, b_final), by = "aphia_id") %>%
  mutate(status = case_when(
    aphia_id %in% NON_FISH_APHIAIDS ~ "now excluded as non-fish (F-B12)",
    is.finite(a_final) & is.finite(b_final) ~ "resolved",
    is.na(fallback_level) ~ "not in v3 (no HL rows)",
    TRUE ~ "unresolved"
  ))
write_csv(res, file.path(out_dir, "dropped_taxa_resolution.csv"))
md <- c(md, "## 1. The 53 taxa dropped under the v2 lookup (F-B8)", "",
        tab(res %>% count(status, name = "taxa")),
        tab(res %>% count(status, fallback_level, name = "taxa")),
        tab(res %>% filter(status != "resolved") %>% select(aphia_id, worms_name, individuals, hauls, status)))

# 2. Coefficients: v2 (May 2026) vs v3 (FishBase 26.06) for taxa with v2 coefficients
cmp <- v2 %>% filter(is.finite(a_final), is.finite(b_final)) %>%
  select(aphia_id, name_v2 = accepted_name, a_v2 = a_final, b_v2 = b_final, level_v2 = fallback_level) %>%
  left_join(v3 %>% select(aphia_id, name_v3 = accepted_name, a_v3 = a_final, b_v3 = b_final,
                          level_v3 = fallback_level, total_N, n_hauls), by = "aphia_id") %>%
  mutate(
    W30_v2 = a_v2 * 30^b_v2, W30_v3 = a_v3 * 30^b_v3,
    W30_ratio = W30_v3 / W30_v2,
    identical_ab = abs(a_v2 - a_v3) < 1e-12 & abs(b_v2 - b_v3) < 1e-12,
    flag_W30_gt10pct = is.finite(W30_ratio) & abs(W30_ratio - 1) > 0.10,
    flag_b_outside = (is.finite(b_v3) & (b_v3 < 2.5 | b_v3 > 3.5)) | (b_v2 < 2.5 | b_v2 > 3.5)
  ) %>%
  arrange(desc(abs(log(W30_ratio))))
write_csv(cmp, file.path(out_dir, "lookup_v2_vs_v3.csv"))
md <- c(md, "## 2. v2 vs v3 coefficients (taxa with v2 coefficients)", "",
        tab(tibble(
          v2_taxa_with_coef = nrow(cmp),
          in_v3 = sum(!is.na(cmp$a_v3)),
          not_in_v3 = sum(is.na(cmp$a_v3)),
          identical_a_b = sum(cmp$identical_ab, na.rm = TRUE),
          W30_change_gt_10pct = sum(cmp$flag_W30_gt10pct),
          b_outside_2.5_3.5 = sum(cmp$flag_b_outside, na.rm = TRUE)
        )),
        "Flagged taxa (|W(30 cm) change| > 10% or b outside 2.5–3.5 in either lookup):", "",
        tab(cmp %>% filter(flag_W30_gt10pct | flag_b_outside) %>%
              transmute(aphia_id, taxon = coalesce(name_v3, name_v2), a_v2, b_v2, a_v3, b_v3,
                        W30_v2_g = W30_v2, W30_v3_g = W30_v3, W30_ratio, level_v2, level_v3,
                        gt10 = flag_W30_gt10pct, b_out = flag_b_outside, N = total_N), 4),
        "Taxa with v2 coefficients absent from v3:", "",
        tab(cmp %>% filter(is.na(a_v3)) %>% select(aphia_id, name_v2, a_v2, b_v2, level_v2)))

# 3. April vs 9 Nov HL
apr <- readRDS(path_april)
nov <- readRDS("outputs/datras_hl_raw.rds")
key6 <- function(d) paste(d$Survey, d$Year, d$Quarter, d$Country, d$Ship, d$HaulNo, sep = "_")
sumry <- function(d, lab) tibble(
  download = lab, rows = nrow(d), hauls = n_distinct(key6(d)), taxa = n_distinct(d$Valid_Aphia),
  sum_HLNoAtLngt = sum(d$HLNoAtLngt), sum_HLNoAtLngt_x_SubFactor = sum(d$HLNoAtLngt * d$SubFactor),
  exact_duplicate_rows = sum(duplicated(d))
)
hl_cmp <- bind_rows(sumry(apr, "9 Apr 2026"), sumry(nov %>% select(names(apr)), "9 Nov 2026 (without sex/category)"),
                    sumry(nov, "9 Nov 2026"))
ka <- unique(key6(apr)); kn <- unique(key6(nov))
by_haul <- full_join(
  apr %>% mutate(k = key6(apr)) %>% group_by(k) %>% summarise(rows_apr = n(), n_apr = sum(HLNoAtLngt * SubFactor), .groups = "drop"),
  nov %>% mutate(k = key6(nov)) %>% group_by(k) %>% summarise(rows_nov = n(), n_nov = sum(HLNoAtLngt * SubFactor), .groups = "drop"),
  by = "k")
diff_hauls <- by_haul %>% filter(is.na(rows_apr) | is.na(rows_nov) | rows_apr != rows_nov | abs(n_apr - n_nov) > 1e-6 * pmax(1, n_apr))
write_csv(diff_hauls, file.path(out_dir, "hl_april_vs_nov_changed_hauls.csv"))
diff_cy <- diff_hauls %>%
  mutate(Country = sapply(strsplit(k, "_"), `[`, 4), Year = sapply(strsplit(k, "_"), `[`, 2)) %>%
  group_by(Country, Year) %>%
  summarise(hauls_changed = n(), only_apr = sum(is.na(rows_nov)), only_nov = sum(is.na(rows_apr)),
            rows_apr = sum(rows_apr, na.rm = TRUE), rows_nov = sum(rows_nov, na.rm = TRUE),
            n_apr = sum(n_apr, na.rm = TRUE), n_nov = sum(n_nov, na.rm = TRUE), .groups = "drop")
write_csv(diff_cy, file.path(out_dir, "hl_april_vs_nov_by_country_year.csv"))
md <- c(md, "## 3. HL: 9 April vs 9 November 2026 download (Q1 1985–2015, after import filters)", "",
        tab(hl_cmp, 8),
        tab(tibble(hauls_both = length(intersect(ka, kn)), only_april = length(setdiff(ka, kn)),
                   only_nov = length(setdiff(kn, ka)), hauls_with_any_change = nrow(diff_hauls),
                   hauls_rows_differ = sum(!is.na(diff_hauls$rows_apr) & !is.na(diff_hauls$rows_nov) & diff_hauls$rows_apr != diff_hauls$rows_nov),
                   hauls_counts_differ = sum(!is.na(diff_hauls$n_apr) & !is.na(diff_hauls$n_nov) & abs(diff_hauls$n_apr - diff_hauls$n_nov) > 1e-6 * pmax(1, diff_hauls$n_apr)))),
        "Changed hauls by country × year:", "", tab(diff_cy, 6))

# 4. GATE 1: effort alignment on the single 9 Nov download (exactly 30 min)
hh <- readRDS("outputs/datras_hh_raw.rds")
al_nov <- align_hl_to_hh(nov, hh, dur_min = 30, dur_max = 30)
al_apr <- align_hl_to_hh(apr, hh, dur_min = 30, dur_max = 30)
gate <- bind_rows(
  al_apr$hauls %>% count(effort_reason, DataType = coalesce(DataType, "(none)")) %>% mutate(hl = "April HL + Nov HH (Branch A)"),
  al_nov$hauls %>% count(effort_reason, DataType = coalesce(DataType, "(none)")) %>% mutate(hl = "Nov HL + Nov HH (Branch B)")
) %>% tidyr::pivot_wider(names_from = hl, values_from = n, values_fill = 0)
write_csv(gate, file.path(out_dir, "gate1_effort_alignment.csv"))
kept_nov <- al_nov$hauls %>% filter(effort_reason == "kept")
md <- c(md, "## 4. GATE 1 effort alignment (exactly 30 min)", "",
        tab(tibble(
          hl = c("April HL + Nov HH (Branch A)", "Nov HL + Nov HH (Branch B)"),
          hl_hauls = c(nrow(al_apr$hauls), nrow(al_nov$hauls)),
          hh_match_rate = c(al_apr$match_rate, al_nov$match_rate),
          kept = c(sum(al_apr$hauls$effort_reason == "kept"), sum(al_nov$hauls$effort_reason == "kept")),
          kept_with_StatRec = c(NA, sum(!is.na(kept_nov$StatRec) & nzchar(kept_nov$StatRec))),
          kept_with_Gear_StNo = c(NA, sum(!is.na(kept_nov$Gear) & !is.na(kept_nov$StNo)))
        ), 6),
        tab(gate),
        "Raw-count check (Nov, after conversion):", "", tab(al_nov$raw_count_check, 6))

# 5. FishGlob haul_id reconstruction from HH (needed for in-house hauls)
env <- new.env(); load("FishGlob_data/outputs/Cleaned_data/NS-IBTS_clean.RData", envir = env)
fg_ids <- env$data %>% filter(quarter == 1, year >= 1985, year <= 2015) %>% distinct(haul_id, stat_rec) %>%
  mutate(join_key = fishglob_join_key(haul_id))
mine <- kept_nov %>% transmute(join_key = haul_key, StatRec,
                           haul_id_hh = make_fishglob_style_haul_id(Survey, Year, Quarter, Country, Ship, Gear, StNo, HaulNo))
m <- inner_join(mine, fg_ids, by = "join_key")
md <- c(md, "## 5. In-house identifiers vs FishGlob (kept hauls also in FishGlob)", "",
        tab(tibble(kept_hauls = nrow(mine), in_fishglob = nrow(m), not_in_fishglob = nrow(mine) - nrow(m),
                   haul_id_identical = sum(m$haul_id_hh == m$haul_id),
                   statrec_identical = sum(normalize_stat_rec(m$StatRec) == normalize_stat_rec(m$stat_rec), na.rm = TRUE))))
write_csv(m %>% filter(haul_id_hh != haul_id | normalize_stat_rec(StatRec) != normalize_stat_rec(stat_rec)),
          file.path(out_dir, "identifier_mismatches_vs_fishglob.csv"))
writeLines(md, file.path(out_dir, "tables.md"))
cat(md, sep = "\n")
