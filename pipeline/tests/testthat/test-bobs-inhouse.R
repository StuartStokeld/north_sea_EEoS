# Branch B: in-house B_obs (EEOS_BOBS_SOURCE = inhouse) and the FishGlob fill, on hand-computed fixtures.

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
})
source_pipeline("h1_common.R")
source_pipeline("datras_constants.R")
source_pipeline("datras_hl_helpers.R")
source_pipeline("datras_state_helpers.R")
source_pipeline("datras_csv_import.R")
source_pipeline("datras_hh_helpers.R")
source_pipeline("h1_join_helpers.R")

lw_fix <- tibble(aphia_id = c(1L, 2L), a_final = c(0.01, 0.02), b_final = c(3, 2.5))

hh_fix <- tibble(
  Survey = "NS-IBTS", Year = 1990L, Quarter = 1L, Country = "XX", Ship = "S1", HaulNo = c(1L, 2L),
  HaulDur = 30, HaulVal = "V", DataType = c("C", "R"), StatRec = c("31F1", "32F2"),
  Gear = "GOV", StNo = c("A1", "A2")
) %>% mutate(haul_key = make_haul_key(Survey, Year, Quarter, Country, Ship, HaulNo), hh_key_n = 1L)

hl_fix <- tibble(
  Survey = "NS-IBTS", Year = 1990L, Quarter = 1L, Country = "XX", Ship = "S1",
  HaulNo =      c(1L,  1L,  1L,  2L),
  Valid_Aphia = c(1L,  2L,  1L,  1L),
  LngtCode =    c("1", "5", "0", "."),
  LngtClass =   c(10,  60,  155, 85),
  HLNoAtLngt =  c(4,   2,   6,   3),   # haul 1 (C): per hour; haul 2 (R): per subsample
  SubFactor =   c(1,   1,   1,   2)
)

inhouse_from_fixture <- function() {
  al <- align_hl_to_hh(hl_fix, hh_fix, min_match_rate = 0)
  st <- build_state_from_hl(al$hl, lw_fix)$haul_state %>%
    left_join(al$hauls %>% select(haul_key, DataType, HaulDur, effort_f, StatRec, Gear, StNo), by = "haul_key") %>%
    normalize_haul_E()
  build_inhouse_haul_table(st) %>% arrange(HaulNumber)
}

test_that("in-house B_obs = sum of raw count x a*L^b over length classes (hand-computed)", {
  h <- inhouse_from_fixture()
  # Haul 1, DataType C, 30 min: raw count = HLNoAtLngt x 30/60.
  #   sp1 "1" class 10 cm  -> L 10.5 cm,   n 2: 2 x 0.01 x 10.5^3   = 23.1525
  #   sp2 "5" class 60 cm  -> L 62.5 cm,   n 1: 1 x 0.02 x 62.5^2.5 = 617.632...
  #   sp1 "0" class 155 mm -> L 15.75 cm,  n 3: 3 x 0.01 x 15.75^3  = 117.2061...
  b1 <- 2 * 0.01 * 10.5^3 + 1 * 0.02 * 62.5^2.5 + 3 * 0.01 * 15.75^3
  # Haul 2, DataType R, SubFactor 2: sp1 "." class 85 mm -> L 8.55 cm, n 3 x 2 = 6: 6 x 0.01 x 8.55^3
  b2 <- 6 * 0.01 * 8.55^3
  expect_equal(h$B_obs, c(b1, b2), tolerance = 1e-12)
  expect_equal(h$B_obs[1], 757.99, tolerance = 1e-4) # 23.1525 + 617.6370 + 117.2061 (rounded)
  # Same bins as E: E_raw = sum n x m^0.75
  e1 <- 2 * (0.01 * 10.5^3)^0.75 + (0.02 * 62.5^2.5)^0.75 + 3 * (0.01 * 15.75^3)^0.75
  expect_equal(h$E_raw[1], e1, tolerance = 1e-12)
  expect_equal(h$N, c(6, 6))
  expect_equal(h$S, c(2L, 1L))
})

test_that("in-house haul table takes stat_rec from HH and builds the FishGlob-style haul_id", {
  h <- inhouse_from_fixture()
  expect_equal(h$stat_rec, c("31F1", "32F2"))
  expect_equal(h$haul_id, c("NS-IBTS 1990 1 XX S1 GOV A1 1", "NS-IBTS 1990 1 XX S1 GOV A2 2"))
  expect_equal(h$join_key, h$haul_key)
  expect_true(all(is.na(h$B_obs_fishglob)))
})

test_that("FishGlob fill: NA taxon weight = count x a*L^b with FishGlob LW and lower-bound lengths", {
  fg <- tibble(
    haul_id = "NS-IBTS 1990 1 XX S1 GOV A1 1",
    accepted_name = c("Taxon one", "Taxon two", "Phrynorhombus norvegicus"),
    verbatim_aphia_id = c(1L, 2L, 3L),
    wgt = c(NA, 0.5, NA)
  )
  lw_fg <- tibble(
    taxa = c("Taxon one", "Taxon two", "Zeugopterus norvegicus", "Zeugopterus norvegicus"),
    genus = c("Taxon", "Taxon", "Zeugopterus", "Phrynorhombus"),
    a = c(0.01, 0.02, 0.1, 0.03), b = c(3, 3, 3, 3)
  )
  bins <- tibble(
    haul_key = "NS-IBTS_1990_1_XX_S1_1", Valid_Aphia = c(1L, 1L, 3L),
    lngt_code = c("1", "0", "1"), LngtClass = c(10, 155, 4), NumberAtLength = c(2, 3, 1)
  )
  out <- fishglob_fill_missing_weights(fg, bins, lw_fg)
  # Taxon one: 2 x 0.01 x 10^3 + 3 x 0.01 x 15.5^3 (lower bounds 10 cm, 155 mm)
  # Phrynorhombus norvegicus -> "Zeugopterus norvegicus" row with genus Phrynorhombus (a = 0.03): 1 x 0.03 x 4^3
  expect_equal(out$B_fill_g, 2 * 0.01 * 10^3 + 3 * 0.01 * 15.5^3 + 0.03 * 4^3, tolerance = 1e-12)
  expect_equal(c(out$n_na_taxa, out$n_filled, out$n_unfilled), c(2L, 2L, 0L))
})

test_that("missing StNo (-9 / empty) is written NA in the haul_id, as FishGlob does", {
  expect_equal(make_fishglob_style_haul_id("NS-IBTS", 1985, 1, "SE", "77AR", "GOV", c("-9", "", NA, "12"), 29),
               paste("NS-IBTS 1985 1 SE 77AR GOV", c("NA", "NA", "NA", "12"), 29))
})
