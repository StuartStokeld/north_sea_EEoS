# FishGlob <-> DATRAS join helpers (H1 pipeline)
# Ensures only hauls with valid normalised E enter the join — prevents null-E artifacts.

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(stringr)
})

#' Build FishGlob Q1 haul table with B_obs (grams) and 6-field join key.
#'
#' Join key matches DATRAS haul_key: Survey_Year_Quarter_Country_Ship_HaulNo.
#' Gear and StNo from FishGlob haul_id are dropped (not in DATRAS HL download).
build_fishglob_haul_table <- function(
    path_fishglob,
    year_min = 1985L,
    year_max = 2015L,
    analysis_quarter = 1L) {
  env <- new.env(parent = emptyenv())
  load(path_fishglob, envir = env)
  if (!exists("data", envir = env)) {
    stop("FishGlob RData must contain object 'data'")
  }
  fg <- env$data

  fg %>%
    filter(
      quarter == analysis_quarter,
      year >= year_min,
      year <= year_max
    ) %>%
    group_by(haul_id) %>%
    summarise(
      B_obs = sum(wgt, na.rm = TRUE) * 1000,
      stat_rec = first(stat_rec),
      year = first(year),
      .groups = "drop"
    ) %>%
    mutate(
      haul_parts = str_split(haul_id, " ", simplify = FALSE),
      join_key = map_chr(haul_parts, function(parts) {
        if (length(parts) < 8L) {
          return(NA_character_)
        }
        paste(parts[1], parts[2], parts[3], parts[4], parts[5], parts[8], sep = "_")
      })
    ) %>%
    filter(!is.na(join_key)) %>%
    select(-haul_parts)
}

#' Restrict DATRAS state to hauls with complete, finite normalised E before join.
prepare_datras_for_join <- function(datras_state) {
  required <- c("haul_key", "S", "N", "E", "E_raw", "m_min")
  missing <- setdiff(required, names(datras_state))
  if (length(missing) > 0L) {
    stop("datras_state missing columns: ", paste(missing, collapse = ", "))
  }

  datras_state %>%
    filter(
      !is.na(E),
      is.finite(E),
      !is.na(E_raw),
      is.finite(E_raw),
      E_raw > 0,
      !is.na(m_min),
      is.finite(m_min),
      m_min > 0,
      !is.na(S),
      !is.na(N),
      N >= S
    )
}

#' Inner join FishGlob B_obs to DATRAS state; validate no null E after join.
join_fishglob_datras <- function(fishglob_haul, datras_ready) {
  joined <- fishglob_haul %>%
    inner_join(datras_ready, by = c("join_key" = "haul_key"))

  n_null_e <- sum(is.na(joined$E))
  if (n_null_e > 0L) {
    stop(
      "Join produced ", n_null_e,
      " hauls with NA E — datras_ready must be pre-filtered; check prepare_datras_for_join()"
    )
  }

  joined
}

#' Document FishGlob and DATRAS hauls that fail to match.
summarise_join_gaps <- function(fishglob_haul, datras_ready) {
  fg_only <- fishglob_haul %>%
    anti_join(datras_ready, by = c("join_key" = "haul_key")) %>%
    mutate(gap_side = "fishglob_no_datras")

  datras_only <- datras_ready %>%
    anti_join(fishglob_haul, by = c("haul_key" = "join_key")) %>%
    mutate(gap_side = "datras_no_fishglob", join_key = haul_key)

  bind_rows(
    fg_only %>% select(gap_side, join_key, year, B_obs, stat_rec),
    datras_only %>%
      select(gap_side, join_key, Year, S, N, E, E_raw, m_min) %>%
      rename(year = Year)
  )
}

#' Assign a single exclusion reason per haul for EEoS filter step.
classify_eeos_exclusion <- function(haul) {
  case_when(
    is.na(haul$E) | !is.finite(haul$E) ~ "na_E",
    is.na(haul$E_raw) | !is.finite(haul$E_raw) ~ "na_E_raw",
    is.na(haul$m_min) | haul$m_min <= 0 ~ "bad_m_min",
    is.na(haul$S) | haul$S < 2 ~ "S_lt_2",
    haul$E <= haul$N ~ "E_le_N",
    haul$N < haul$S ~ "N_lt_S",
    is.na(haul$B_obs) | haul$B_obs <= 0 ~ "bad_B_obs",
    TRUE ~ "passed"
  )
}

#' Apply EEoS input filters (same rules as build_eeos_predictions.R).
filter_eeos_inputs <- function(haul_joined) {
  haul_joined %>%
    filter(
      !is.na(E),
      is.finite(E),
      !is.na(E_raw),
      !is.na(m_min),
      m_min > 0,
      S >= 2,
      E > N,
      N >= S,
      !is.na(B_obs),
      B_obs > 0
    )
}

#' Standard haul_state_variables columns for downstream scripts.
select_haul_state_columns <- function(haul_joined) {
  haul_joined %>%
    select(
      haul_id,
      haul_key = join_key,
      year,
      stat_rec,
      S,
      N,
      E,
      E_raw,
      B_obs,
      m_min,
      m_min_epsilon,
      min_epsilon,
      n_species_with_lw,
      m_min_method
    )
}

# ---------------------------------------------------------------------------
# B_obs sources (EEOS_BOBS_SOURCE): "inhouse" (primary) or "fishglob" (sensitivity)
# ---------------------------------------------------------------------------

#' FishGlob-style haul_id from DATRAS fields: "Survey Year Quarter Country Ship Gear StNo HaulNo".
#' Missing StNo (DATRAS "-9" or empty) is written "NA", as in FishGlob.
make_fishglob_style_haul_id <- function(Survey, Year, Quarter, Country, Ship, Gear, StNo, HaulNo) {
  StNo <- as.character(StNo)
  StNo[is.na(StNo) | StNo %in% c("", "-9")] <- "NA"
  paste(Survey, Year, Quarter, Country, Ship, Gear, StNo, HaulNo)
}

#' In-house B_obs haul table: B_obs = B_inhouse_g (sum of raw count x a*L^b over the same length bins,
#' species pool, midpoints, DataType conversion and LW table as E); stat_rec from HH StatisticalRectangle.
#' Optionally attaches FishGlob B_obs (B_obs_fishglob) for comparison; it is not used as the response.
build_inhouse_haul_table <- function(datras_ready, fishglob_haul = NULL) {
  required <- c("haul_key", "Survey", "Year", "Quarter", "Country", "Platform", "HaulNumber",
                "Gear", "StNo", "StatRec", "B_inhouse_g")
  missing <- setdiff(required, names(datras_ready))
  if (length(missing) > 0L) {
    stop("datras state missing columns for in-house B_obs: ", paste(missing, collapse = ", "),
         " (re-run build_datras_state_variables.R)")
  }
  out <- datras_ready %>%
    mutate(
      haul_id = make_fishglob_style_haul_id(Survey, Year, Quarter, Country, Platform, Gear, StNo, HaulNumber),
      join_key = haul_key,
      year = Year,
      stat_rec = StatRec,
      B_obs = B_inhouse_g
    )
  if (!is.null(fishglob_haul)) {
    out <- out %>%
      left_join(fishglob_haul %>% select(join_key, B_obs_fishglob = B_obs), by = "join_key")
  } else {
    out$B_obs_fishglob <- NA_real_
  }
  out
}

#' Fill FishGlob taxon weights that are NA (FishGlob's length-weight join failed, audit F-B9) from the
#' DATRAS lengths with FishGlob's OWN length-weight table, matched by taxon name, and FishGlob's length
#' convention (lower bound of the class: LngtClass/10 for "." and "0", LngtClass for "1" and "5").
#' Phrynorhombus norvegicus is matched to the table row "Zeugopterus norvegicus" with genus Phrynorhombus.
#' Taxa without length rows (weight-only records) cannot be filled and are counted.
#'
#' @param fg FishGlob rows (Q1, analysis years) with haul_id, accepted_name, verbatim_aphia_id, wgt (kg).
#' @param hl_bins Effort-aligned HL bins (clean_hl_raw(..., non_fish = integer(0)) on align_hl_to_hh()$hl),
#'   with haul_key, Valid_Aphia, lngt_code, LngtClass and NumberAtLength (raw per-haul counts).
#' @param lw_fg FishGlob length-weight table (taxa, genus, a, b).
#' @return Per haul (join_key): B_fill_g and counts of NA, filled and unfilled taxa.
fishglob_fill_missing_weights <- function(fg, hl_bins, lw_fg) {
  fg <- fg %>% mutate(join_key = fishglob_join_key(haul_id))
  lw_name <- lw_fg %>%
    filter(is.finite(a), is.finite(b)) %>%
    distinct(taxa, .keep_all = TRUE) %>%
    select(taxa, a_fg = a, b_fg = b)
  phryn <- lw_fg %>%
    filter(taxa == "Zeugopterus norvegicus", genus == "Phrynorhombus", is.finite(a), is.finite(b)) %>%
    slice(1)
  if (nrow(phryn) == 1L) {
    lw_name <- bind_rows(lw_name, tibble(taxa = "Phrynorhombus norvegicus", a_fg = phryn$a, b_fg = phryn$b))
  }
  na_taxa <- fg %>%
    group_by(join_key, accepted_name) %>%
    summarise(any_na = any(is.na(wgt)), aphia_ids = list(unique(verbatim_aphia_id)), .groups = "drop") %>%
    filter(any_na)
  aphia_map <- fg %>% distinct(verbatim_aphia_id, accepted_name)
  est <- hl_bins %>%
    filter(haul_key %in% na_taxa$join_key) %>%
    inner_join(aphia_map, by = c("Valid_Aphia" = "verbatim_aphia_id")) %>%
    semi_join(na_taxa, by = c("haul_key" = "join_key", "accepted_name")) %>%
    left_join(lw_name, by = c("accepted_name" = "taxa")) %>%
    mutate(L_fg = ifelse(lngt_code %in% c(".", "0"), LngtClass / 10, LngtClass),
           w_g = NumberAtLength * a_fg * L_fg^b_fg) %>%
    group_by(join_key = haul_key, accepted_name) %>%
    summarise(w_fill_g = if (all(is.finite(w_g))) sum(w_g) else NA_real_, .groups = "drop")
  na_taxa %>%
    select(join_key, accepted_name) %>%
    left_join(est, by = c("join_key", "accepted_name")) %>%
    group_by(join_key) %>%
    summarise(
      n_na_taxa = n(),
      n_filled = sum(is.finite(w_fill_g)),
      n_unfilled = sum(!is.finite(w_fill_g)),
      B_fill_g = sum(w_fill_g, na.rm = TRUE),
      .groups = "drop"
    )
}

#' 6-field DATRAS join key from a FishGlob haul_id (drops Gear and StNo).
fishglob_join_key <- function(haul_id) {
  vapply(strsplit(haul_id, " ", fixed = TRUE), function(parts) {
    if (length(parts) < 8L) return(NA_character_)
    paste(parts[1], parts[2], parts[3], parts[4], parts[5], parts[8], sep = "_")
  }, character(1))
}
