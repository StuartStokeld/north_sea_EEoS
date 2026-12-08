# North Sea EEoS: methods protocol

This protocol describes, step by step, how the analysis works. It extends the methods section of the manuscript: the content is the same, but each step is given in full, with the exact filters, formulas and code locations, so that the test can be repeated from the raw downloads. It also records the key decisions, assumptions and known data gaps.

The analysis tests three hypotheses on North Sea IBTS Quarter 1 hauls, 1985–2015:

| ID | Question | Response | Predictor |
| --- | --- | --- | --- |
| H1 | Does the ecological equation of state (EEoS; Harte et al. 2022) predict haul biomass from S, N and E, with no fitted parameters? | ln B_obs | ln B_pred (strict 1:1) |
| H2 | Is EEoS failure related to where fishing is chronically heavy? | \|ln B_obs − ln B_pred\| | FP_between × phase |
| H3 | Is EEoS failure related to years of above- or below-average fishing at a site? | \|ln B_obs − ln B_pred\| | FP_within × phase |

Unit of observation: one valid 30-minute haul, nested in an ICES statistical rectangle (0.5° latitude × 1° longitude). All logarithms are natural logarithms (ln).

**Contents**

- 0 Setup: [0.1 Data sources](#01-data-sources) · [0.2 Software and reproducibility](#02-software-and-reproducibility)
- 1 Data processing: [1.1 DATRAS processing](#11-datras-processing) · [1.2 Length–weight lookup](#12-lengthweight-lookup) · [1.3 State variables and observed biomass](#13-state-variables-and-observed-biomass)
- 2 Analysis: [2.1 EEoS prediction and H1](#21-eeos-prediction-and-h1) · [2.2 Fishing pressure](#22-fishing-pressure) · [2.3 H2/H3 analysis set and primary model](#23-h2h3-analysis-set-and-primary-model) · [2.4 Robustness and sensitivity tests](#24-robustness-and-sensitivity-tests)
- 3 Decisions and limitations: [3.1 Decisions](#31-decisions) · [3.2 Key assumptions](#32-key-assumptions) · [3.3 Data gaps and known limitations](#33-data-gaps-and-known-limitations)
- [4 Run order and checkpoints](#4-run-order-and-checkpoints) · [Sources](#sources)

---

## 0.1 Data sources

The primary analysis uses one DATRAS download, one FishBase release and one fishing-effort reconstruction. FishGlob is used only in a sensitivity analysis.

| Source | Product and version | Accessed | Provides |
| --- | --- | --- | --- |
| ICES DATRAS | "Unaggregated trawl and biological information", NS-IBTS, Q1, 1985–2015; one CSV, "new header" format, HH and HL blocks. Cite as: ICES Database of Trawl Surveys (DATRAS), Extraction 9 November 2026 of North Sea International Bottom Trawl Survey (NS-IBTS). ICES, Copenhagen. | 9 Nov 2026 | Haul records (HH): duration, validity, DataType, rectangle. Length-frequency records (HL): taxon, length class, count, subsampling factor |
| FishBase | Release 26.06 via `rfishbase` (Froese & Pauly 2026) | Nov 2026 | Length–weight coefficients a, b |
| WoRMS | REST service via `worrms`, cached | Nov 2026 | Accepted name, rank, genus and family for each AphiaID |
| Couce et al. (2020) | Reconstruction of North Sea trawling effort 1985–2015, v2 ([doi:10.14466/CefasDataHub.61](https://doi.org/10.14466/CefasDataHub.61)) | 2026 | Otter and beam trawling hours per rectangle-year |
| ICES rectangles | Shapefile in `gis/` | — | Queen contiguity and rectangle centroids |
| FishGlob (sensitivity only) | `NS-IBTS_clean.RData`, commit acde3dc (tags v2.0.2/v2.1; [doi:10.5281/zenodo.19056965](https://doi.org/10.5281/zenodo.19056965)); DATRAS extraction July 2021 | 2026 | Alternative B_obs, compared on the shared hauls |

DATRAS CSV import:

- The file holds an HH block followed by an HL block with its own header. `read_ices_csv_blocks()` splits them.
- New-header columns are renamed to the pipeline's names: `Platform → Ship`, `HaulNumber → HaulNo`, `HaulDuration → HaulDur`, `HaulValidity → HaulVal`. The survey name is taken from `DATRASSurvey`; the `Survey` field holds the code "G1022".
- Outputs: `outputs/datras_hh_raw.rds` (`pipeline/import_datras_hh.R`) and `outputs/datras_hl_raw.rds`.
- Checkpoint: 1,372,064 HL rows and 12,389 hauls in Q1 1985–2015.

## 0.2 Software and reproducibility

All processing runs in R 4.6.1 from the repository root; the EEoS solver is the reference Python code, called from R with `reticulate`.

| Component | Version / source | Role |
| --- | --- | --- |
| R | 4.6.1; packages pinned in `renv.lock` | All processing and models |
| `spaMM` | from `renv.lock` | Primary CAR model (`fitme`, REML) |
| `spdep` | from `renv.lock` | Queen contiguity and k-nearest-neighbour weights |
| `rfishbase` | FishBase release 26.06 | Length–weight coefficients |
| `worrms` | cached to CSV after first run | AphiaID → accepted name, genus, family |
| EEoS (`biomass.py`) | [micbru/equation_of_state](https://github.com/micbru/equation_of_state), commit a96f406, unmodified | B_pred for each haul |
| Python | `.venv`, requirements in `local_env_upload_28-7/python_requirements.txt` | Runs `biomass.py` |

Reproducibility controls:

- **Seeds:** every resampling script reads `SEED` (default 42) and gives replicate *i* the seed `SEED + i`.
- **Output folders:** every live script writes to `EEOS_OUTPUT_DIR` (default `outputs/`). Shared inputs (HL, HH, lookups) are always read from `outputs/`.
- **B_obs switch:** `EEOS_BOBS_SOURCE` = `inhouse` (default, primary) or `fishglob` (FishGlob B_obs; available but not run for the reported results).
- **Tests:** `pipeline/tests/testthat/` holds unit tests, hand-computed fixtures (including in-house B_obs) and input contracts. Run them after any change. The only expected failure is audit finding F-A11, a logged limitation (see [3.3](#33-data-gaps-and-known-limitations) and `AUDIT.md`).
- **Not in git:** the raw ICES CSV (~251 MB), the FishGlob clone, `biomass.py`, the Couce CSV and the Python environment. `local_env_upload_28-7/README.md` explains how to restore them.

---

## 1.1 DATRAS processing

HL records are first aligned to their HH haul record, so every count is converted to the number caught in that haul and only standard tows are kept (`align_hl_to_hh()`, `pipeline/R/datras_hh_helpers.R`).

**Haul selection**, applied in this order. Each dropped haul is logged with its reason in `outputs/datras_effort_alignment_summary.csv`.

1. Q1, years 1985–2015.
2. Haul key = Survey_Year_Quarter_Country_Ship_HaulNo. Every HL haul must match exactly one HH record (`no_hh`, `ambiguous_hh_key`). The run stops if fewer than 95% match; the expected rate is 100%.
3. `HaulVal == "V"` (valid haul).
4. `DataType` in C, R, P or S.
5. `HaulDur == 30` minutes exactly. The NS-IBTS standard tow is 30 min, and tows under 15 min are invalid (ICES 2020, §2.5.4).

**Hauls kept:** 10,406 (C 8,771; R 1,543; P 92).

**Raw counts.** DATRAS stores counts differently by DataType (ICES 2014):

- **C:** counts per hour of hauling, with SubFactor = 1.
- **R and S:** counts per haul before raising for subsampling.
- **P:** pseudocategory subsampling, treated like R.

Each length-class row is converted to the raw number in the haul:

```math
n_{\text{raw}} = \text{HLNoAtLngt} \times \text{SubFactor} \times f, \qquad f = \begin{cases} \text{HaulDur}/60 & \text{DataType C} \\ 1 & \text{R, P, S} \end{cases}
```

### 1.1.1 No standardisation to a common tow duration

Counts stay as the numbers actually caught in each haul. They are not converted to a rate such as catch per hour. There are two reasons:

- **It is not needed.** Every retained haul lasted exactly 30 minutes, so all hauls represent the same sampling effort. Their counts are already directly comparable.
- **It could not be done consistently.** N, E and B grow roughly in proportion to time towed, so they could in principle be rescaled. Species richness cannot: a tow twice as long does not find twice as many species, and no defensible formula converts S from one duration to another. Rescaling N, E and B but not S would mix state variables measured on different amounts of effort. EEoS requires all four to describe one and the same community sample.

The DataType C conversion above is therefore not a standardisation. It only undoes DATRAS's per-hour storage format, returning each count to what was caught in the 30-minute haul. This is also why hauls of other durations are excluded rather than adjusted (decision D1).

### 1.1.2 Row filters and length classes

Row filters (`clean_hl_raw()`, `pipeline/R/datras_hl_helpers.R`). A length row is dropped if:

- its `Valid_Aphia` is missing;
- its taxon is on the non-fish list (`NON_FISH_APHIAIDS` in `pipeline/R/datras_constants.R`: cephalopods, crustaceans, bivalves, including *Ostrea edulis* and *Todarodes*);
- its count is missing or ≤ 0;
- its `LngtClass` is missing;
- its `LngtCode` is unknown.

Rows split by sex or catch category are separate records, and all are kept and summed.

Length-class midpoints (ICES LngtCode vocabulary). `LngtClass` is the lower edge of the class.

| LngtCode | Class width | LngtClass unit | Midpoint L (cm) |
| --- | --- | --- | --- |
| `.` | 1 mm | mm | (LngtClass + 0.5) / 10 |
| `0` | 0.5 cm | mm | (LngtClass + 2.5) / 10 |
| `1` | 1 cm | cm | LngtClass + 0.5 |
| `5` | 5 cm | cm | LngtClass + 2.5 |

The ICES rectangle of each haul comes from HH `StatisticalRectangle`.

## 1.2 Length–weight lookup

One length–weight table, W = a·L^b (W in g, L in cm; Froese 2006), sets individual mass for every quantity that depends on mass: E, m_min and B_obs. It covers all 220 fish taxa in the retained HL rows, with none unresolved. Script: `pipeline/build_lw_lookup.R`; output: `outputs/fishbase_lw_lookup_v3.csv`.

Build steps:

1. **Taxon list:** the AphiaIDs of the effort-aligned, filtered HL rows, i.e. the IDs the pipeline joins on.
2. **Names:** each AphiaID is resolved through WoRMS to accepted name, rank, genus and family. Responses are cached to CSV so re-runs work offline.
3. **Match:** WoRMS names are matched to FishBase valid names, then FishBase 26.06 length–weight records are pulled for the matched species.
4. **Species record:** one record per species, chosen by length type (TL > FL > SL > untyped > other), then by the largest sample size (`Number`). Records with non-finite a or b are excluded.
5. **Fallbacks:** taxa without a species record (including taxa identified only to genus or family) take the arithmetic mean of a and of b over TL or untyped records, from the first tier that exists:
    1. records of the same genus among species in the list;
    2. records of the same family among species in the list;
    3. records of all FishBase species of that genus;
    4. records of all FishBase species of that family.
6. **Family conflicts:** where WoRMS and FishBase place a genus in different families, the FishBase family is used, so the genus finds its FishBase relatives.

Each row records its tier (`fallback_level`), the record's length type and the FishBase match. The pipeline joins the lookup to HL on AphiaID. Rows whose computed mass is non-finite or ≤ 0 are dropped.

## 1.3 State variables and observed biomass

All four EEoS quantities (S, N, E, B_obs) come from the same raw counts, the same length-class midpoints and the same length–weight table. They are therefore internally consistent descriptions of one set of individuals. Code: `build_state_from_hl()` and `aggregate_haul_state_from_bins()` in `pipeline/R/`, and the in-house B_obs in `pipeline/R/h1_join_helpers.R`.

For haul *h*, let each retained length-class row *i* have raw count n_i and midpoint L_i (cm), and let its taxon have coefficients a and b:

```math
m_i = a\,L_i^{\,b} \quad (\text{g})
```

| Quantity | Definition | Units |
| --- | --- | --- |
| S | Number of distinct AphiaIDs with at least one retained row | taxa |
| N | Σ n_i | individuals |
| E_raw | Σ n_i · m_i^0.75 | g^0.75 |
| m_min | min m_i: the mass at the smallest length-class midpoint of any taxon in the haul | g |
| E | E_raw / m_min^0.75 | dimensionless |
| B_obs | Σ n_i · m_i | g |

Why E is normalised: the METE partition function underlying EEoS sets the smallest individual's metabolic rate to 1 (Harte 2011). Dividing by m_min^0.75 puts E on that scale, and B_pred is converted back to grams by multiplying by m_min (see 2.1).

B_obs is a modelled biomass, not a weighed catch: it applies the length–weight table to the counted individuals. This is the standard EEoS design (Harte et al. 2022 derive B and E from individual measurements via allometry). EEoS predicts how biomass is distributed among individuals given S, N and E, not an independently weighed total. Why a single length–weight table is used, and why measured catch weight is not, is set out in decisions D3 and D4 and in [3.3](#33-data-gaps-and-known-limitations).

**Haul filters before the EEoS solve:**

| Filter | Reason |
| --- | --- |
| E_raw > 0 and finite; m_min > 0 and finite | Valid masses required |
| N ≥ S | Each taxon has at least one individual |
| S ≥ 2 | EEoS needs more than one species |
| E > N | Each individual has ε ≥ 1 after normalisation, so E ≥ N; E = N leaves no distribution to solve |
| B_obs > 0 | Log scale |

Checkpoint: 10,404 hauls pass. Hauls removed at each filter are written to `outputs/datras_excluded_hauls.csv` and `outputs/h1_filter_exclusions.csv`.

---

## 2.1 EEoS prediction and H1

Each haul's S, N and normalised E go to the unmodified reference function `biomass()` in `biomass.py`, which returns a dimensionless biomass; multiplying by m_min gives B_pred in grams. Script: `pipeline/build_eeos_predictions.R`.

EEoS (Harte et al. 2022) combines the METE structure function R(n, ε | S, N, E) with metabolic scaling ε ∝ m^(3/4). With the smallest individual's mass and metabolic rate set to 1, each individual's mass is ε^(4/3), so:

```math
B_{\text{pred}} = m_{\min} \cdot S \sum_{n} n \int \varepsilon^{4/3}\, R(n, \varepsilon \mid S, N, E)\, d\varepsilon
```

There are no free parameters.

**Failed solves.** `biomass.py` solves for the METE Lagrange multipliers and checks only positive constraint deviations. The pipeline therefore checks the absolute deviation of each constraint itself. A haul is excluded, and logged to `outputs/eeos_failed_hauls.rds` with its reason, if:

- the solver errors;
- the returned biomass is non-finite or ≤ 0; or
- any |constraint deviation| exceeds the tolerance in `build_eeos_predictions.R`.

Checkpoint: 10,399 hauls solve (5 excluded).

**Residual.** Per haul, on the log scale:

```math
r = \ln B_{\text{obs}} - \ln B_{\text{pred}}, \qquad |r| = \left|\ln B_{\text{obs}} - \ln B_{\text{pred}}\right|
```

|r| is the magnitude of EEoS failure regardless of direction: a two-fold over- or under-prediction both give ln 2 ≈ 0.69. It is the response in H2 and H3. The signed r is kept for diagnostics.

**H1 metrics.** All are computed on ln B against a strict 1:1 line, with no slope or intercept fitted (`pipeline/run_h1_harte_baseline.R`, `pipeline/R/h1_common.R`):

| Metric | Definition | Explanation |
| --- | --- | --- |
| 1:1 log R² | 1 − Σ(ln B_obs − ln B_pred)² / Σ(ln B_obs − mean ln B_obs)² | Absolute agreement; can be negative |
| Pearson r | cor(ln B_obs, ln B_pred) | Association, ignoring scale |
| Mean log bias | mean(ln B_obs − ln B_pred) | Systematic offset; negative = over-prediction |
| Bias-removed R² | 1:1 log R² after shifting ln B_pred by the mean log bias | Agreement if the offset were removed |
| Median B_pred / B_obs | median of the ratio | Typical over-prediction factor |

**Reference predictor.** An unfitted productivity map, B ≈ E × m_min (calibrated E, in grams-equivalent), is scored with the same metrics. It shows how much of EEoS's fit metabolic rate alone already provides. A null model (`pipeline/run_h1_null_model.R`) and the ln E reference (`pipeline/run_h1_lne_reference.R`) are reported alongside.

## 2.2 Fishing pressure

Fishing pressure is each haul's rectangle-year trawling effort on the log scale, split into a long-run spatial part (FP_between, for H2) and a year-to-year part (FP_within, for H3). The split follows Bell & Jones (2015), so the two are not conflated.

**Effort** (`pipeline/import_couce_fishing_effort.R`, `pipeline/R/h2_couce_helpers.R`):

1. Keep Couce rows with `Data_type == "Reconstructed"`, gear Otter or Beam, years 1985–2015, and a valid rectangle and hours.
2. Sum hours by rectangle, year and gear. Total hours = otter + beam, with a missing gear counted as 0.
3. Each haul takes the total hours of its own rectangle and year. Hauls whose rectangle-year has no Couce record are dropped (inner join).

**Decomposition** (`add_fp_within_between()`, `pipeline/R/h2h3_within_between_helpers.R`), computed on the H2/H3 haul set:

```math
x_{h} = \ln(\text{hours}_{r(h),\,y(h)} + 1)
```

```math
\text{FP}_{\text{between},r} = \frac{1}{n_r} \sum_{h \in r} x_h, \qquad \text{FP}_{\text{within},h} = x_h - \text{FP}_{\text{between},r(h)}
```

- FP_between is the haul-weighted mean over all of rectangle *r*'s hauls in 1985–2015, one value per rectangle. It describes how heavily a place is fished in general.
- FP_within is shared by all hauls in a rectangle-year. Because FP_between is the haul-weighted mean, FP_within averages exactly zero over each rectangle's hauls, and the two components are uncorrelated across hauls; `fp_within_between_checks()` verifies both properties on every run. This follows from the haul weighting: with a year-weighted mean, FP_within would not average zero within a rectangle.
- Because the mean is haul-weighted, years with more hauls count more. A year-weighted mean is tested as a sensitivity analysis (Table S6, [2.4](#24-robustness-and-sensitivity-tests)).

**Policy phases** (`phase_v2`), assigned by haul year, independently of the decomposition:

| Phase | Years | Opening anchor |
| --- | --- | --- |
| 1 | 1985–1991 | Baseline before the 1992 reform |
| 2 | 1992–2001 | 1992 Common Fisheries Policy reform (European Commission 1992) |
| 3 | 2002–2007 | 2002 Common Fisheries Policy reform (European Commission 2002) |
| 4 | 2008–2015 | 2008 long-term management plans and Marine Strategy Framework Directive (European Union 2008) |

## 2.3 H2/H3 analysis set and primary model

H2 and H3 are tested in one shared model: a Gaussian spatial mixed model of |r| on both fishing-pressure components, each interacting with phase, with a CAR random intercept per rectangle.

**Analysis set** (`pipeline/build_h2_rectangle_panel.R`, `build_feasibility_data()`):

1. Start from the hauls that solved in H1.
2. Keep rectangles with at least 10 such hauls over 1985–2015 (`H2_MIN_HAULS_DEFAULT`) and a Couce record.
3. Keep hauls whose rectangle-year has Couce hours.
4. The rectangle set must equal the rows of the adjacency matrix, or the run stops.

Checkpoint: 8,938 hauls in 158 rectangles.

**Spatial structure.** Queen contiguity between the 158 rectangles (shared edge or corner) is built in the live pipeline from the ICES rectangle shapefile with `spdep::poly2nb(queen = TRUE)` and stored as a binary adjacency matrix.

**Model** (`pipeline/run_h2h3_phase_v2_reporting.R`; fit saved to `outputs/primary_model_v2.rds`):

```math
|r_h| = \beta_0 + \beta_{p} + (\beta_B + \beta_{B,p})\,\text{FP}_{\text{between}} + (\beta_W + \beta_{W,p})\,\text{FP}_{\text{within}} + u_{r(h)} + \epsilon_h
```

In `spaMM`:

```r
fitme(abs_residual ~ FP_between * phase_v2 + FP_within * phase_v2 + adjacency(1 | stat_rec),
      adjMatrix = adjMatrix, method = "REML")
```

Here u is the CAR random intercept: each rectangle's intercept, given its neighbours, depends on its neighbours' intercepts, with the spatial correlation estimated. ε ~ N(0, σ²), with identity link. Phase 1985–1991 is the reference level.

**Phase-specific slopes.** The H2 slope in phase *p* is β_B + β_{B,p}, with β_{B,1} = 0; H3 works the same way with β_W. Each slope's standard error is the square root of cᵀVc, where V is the fixed-effect covariance matrix and c picks the main and interaction terms. Tests are two-sided Wald z tests.

**Multiplicity.** Bonferroni correction within each family of four phase slopes (H2 and H3 separately, as distinct pathways): p_bonf = min(1, 4p), significant if p_bonf < 0.05 (equivalently raw p < 0.0125).

**Reading the slopes.** A positive slope means more fishing pressure goes with larger EEoS failure. Because nearly all hauls are over-predicted (see [3.3](#33-data-gaps-and-known-limitations)), |r| ≈ −r here. Signed-residual slopes are therefore reported alongside as a diagnostic, to show whether a slope reflects the size of the failure or its direction.

## 2.4 Robustness and sensitivity tests

Each test refits the primary CAR model with one thing changed, and reports the eight phase slopes against the primary fit. Resampling uses `SEED = 42`, with replicate *i* seeded `SEED + i`.

| Test | Description | Replicates | Reported | Script |
| --- | --- | --- | --- | --- |
| Rectangle subsampling (Tables S1 H2, S2 H3) | Refit on a random subset of rectangles, drawn without replacement, at 80%, 60% and 40% of the 158 | 1,000 per fraction | Per slope: share of converged fits matching the full-sample sign, and share matching sign and raw p < 0.05 | `run_h2h3_rectangle_subsampling_car_refit.R` |
| Spatial permutation (H2; Table S3) | FP_between values are shuffled among rectangles; \|r\|, FP_within, phase and neighbours stay fixed | 1,000 | Two-sided permutation p = (#\|β_perm\| ≥ \|β_obs\| + 1) / (n + 1) per phase | `permutation_bootstrap_FP_between_CAR.R` |
| Spatial lag (spillover; Tables S4 slopes, S5 permutation) | Adds a lag term × phase. The lag is the mean FP_between of each rectangle's 4 nearest rectangles by centroid (row-standardised, self excluded) | 1 fit (+ 1,000 permutations) | Local and lag slopes per phase (Wald p: `run_results_stats.R`) | `build_knn_spatial_weights.R`, `run_h2h3_spec_a_car_identifiability.R`, `permutation_bootstrap_FP_between_CAR_spec_a.R` |
| FP_between weighting (Table S6) | FP_between = mean of ln(hours + 1) over the rectangle's distinct survey years (each year once) instead of its hauls; FP_within = haul value − that mean. Same data, adjacency and formula | 1 fit | Correlation of haul- and year-weighted FP_between over the 158 rectangles, largest difference, eight slopes with Bonferroni p against the primary fit | `run_fp_weighting_sensitivity.R` |
| Length–weight table | Previous FishBase lookup (`fishbase_lw_lookup_v2.csv`) | 1 run (H1 + primary model) | H1 metrics and slopes; B_pred v3/v2 ratio and share of hauls within ±5% | `EEOS_LW_LOOKUP=v2` run into `outputs/variants/B2_v2/`, compared by `run_lw_lookup_sensitivity.R` |
| FishGlob B_obs comparison | FishGlob B_obs comparison on the 10,172 shared hauls (ratio and H1 metrics) | No refit | In-house / FishGlob B_obs ratio (overall and by country); H1 metrics on the shared hauls | `run_results_stats.R` section E |
| Measured catch weight (H1) | B_obs replaced by the DATRAS weighed catch (`CatCatchWgt`): one weight per haul × taxon × category, summed across sexes only where the sex weights differ, DataType C × HaulDur/60, same taxa as S, N and E. Complete hauls only; country-years with median weighed / modelled < 0.2 are flagged ×10 (0.05–0.2) or ×100 (< 0.05) and excluded | 1 run (H1 only) | Haul breakdown (49% incomplete, 13% flagged, 38% reliable); on reliable hauls, weighed / modelled ratio (median, 5–95%) and r² of the logs, and H1 metrics with weighed vs modelled B_obs on the same hauls; Figure S1 | `run_h1_measured_weight_check.R`; figure `pipeline/figures/figS1_measured_vs_modelled.R` |

---

## 3.1 Decisions

These are the analytical choices a replication must keep, each with its reason and the alternative held as a sensitivity test where one exists.

| # | Decision | Reason | Alternative / sensitivity |
| --- | --- | --- | --- |
| D1 | Hauls of exactly 30 min | The NS-IBTS standard tow is 30 min (ICES 2020, §2.5.4). Species richness cannot be rescaled to a different tow duration, so hauls of other durations are excluded rather than standardised (see 1.1.1) | A 26–34 min window was considered; not adopted, as exactly 30 min retains enough hauls (10,406) |
| D2 | DataType C counts × HaulDur/60; P treated as raw | DATRAS FAQ: C is per hour with SubFactor = 1; P is subsampled like R | — |
| D3 | B_obs = Σ n·a·L^b from the same rows and table as E | Keeps B, E and m_min internally consistent: one set of allometric parameters per species, so errors are not compounded across two tables | FishGlob B_obs comparison on the shared hauls |
| D4 | Measured catch weight not used | Incomplete for 49% of hauls (only 10% of GB-SCT and 16% of NL hauls are complete), and a further 13% lie in country-year blocks recorded ~10× or ~100× too small, leaving 38% reliable (see 3.3) | Measured-weight check on the 38% reliable hauls (2.4) |
| D5 | FishBase 26.06; one record per species (TL > FL > SL > untyped > other, then largest n) | Total length matches DATRAS lengths; larger samples are more reliable | Previous lookup (v2) |
| D6 | Fallback a and b = arithmetic means over the genus, then family | Simple and transparent | Bayesian length–weight priors (Froese et al. 2014) not used |
| D7 | E normalised by m_min^0.75; B_pred × m_min | METE boundary condition (smallest individual ε = 1) | — |
| D8 | FP_between haul-weighted | Standard within–between centring; FP_within sums to zero within each rectangle | Year-weighted mean: tested (Table S6): H2 unchanged; H3 1992–2001 and 2002–2007 become Bonferroni-significant |
| D9 | ln(hours + 1), otter + beam, missing gear = 0 | Skewed effort; keeps zero-effort rectangle-years | — |
| D10 | Phases anchored on 1992, 2002, 2008 policy | A priori policy eras, not fitted breakpoints | — |
| D11 | CAR random intercept, queen contiguity, REML | Neighbouring rectangles share unmeasured conditions | kNN spatial lag |
| D12 | Bonferroni, m = 4 per family | Four phase slopes per hypothesis; H2 and H3 are distinct pathways | Raw p also reported |
| D13 | Rectangles need ≥ 10 hauls | Stable rectangle estimates | Rectangle subsampling |

## 3.2 Key assumptions

- **Fixed allometry.** One a and b per taxon, the same across years, sexes, seasons and regions. Fish condition (weight at length) is assumed not to vary.
- **Representative hauls.** A 30-min haul samples the community well enough for S, N, E and B. Catchability is assumed equal across species, sizes and years, with no correction applied. Corrections could erase or invent the disturbance signal, so they are diagnostics only.
- **Matched scale of fishing pressure.** A rectangle-year total (about 30 × 30 nautical miles, one year) is assumed to represent the trawling history experienced by the haul's community.
- **Midpoints for individual mass.** Every individual in a length class is assumed to have the mass at the class midpoint.
- **Valid taxon codes.** DATRAS `Valid_Aphia` is assumed correct; taxa recorded only to genus or family count as one taxon in S.

## 3.3 Data gaps and known limitations

The first two rows matter most. The first is why a single length–weight table is used for B_obs and for E (and so B_pred), rather than two. The second is why measured catch weight is not used instead.

| Gap | Size | Handling |
| --- | --- | --- |
| FishBase length–weight records vary widely in quality. For the same species, predicted weights at 30 cm can differ several-fold between records, and some are implausible (Courtney et al. 2011) | Unknown per taxon | One table for B_obs, E and m_min, so a species' error is the same in all three rather than differing between two tables. Lookup-version sensitivity run |
| Measured catch weight (`CatCatchWgt`): weights reported before 2004 contain unit errors (ICES 2022, §3.3); in our data these are whole country-year blocks ~100× too small (DE, DK, GB, NO, SE, 1985–2003). We also found Norwegian weights ~10× too small in 2010, 2011, 2014 and 2015. Weights repeated on each sex or subcategory record inflate summed totals by up to 3× (ICES 2023) | 49% of hauls incomplete; a further 13% in whole country-year blocks recorded ~100× too small (DE, DK, GB, NO, SE, 1985–2003) or ~10× too small (NO 2010, 2011, 2014, 2015); 38% reliable | Not used as B_obs (D4). Compared with modelled B_obs on the 38% reliable hauls (2.4) |
| Length type: 6 SL records, 1 untyped and 1 "other" are applied to DATRAS total lengths (audit finding F-A11). This overstates mass for SL | 0.004% of individuals, in 103 hauls; *Gymnammodytes semisquamatus* (untyped) is 62% of one haul's biomass | Logged limitation; conversion with FishBase length–length tables is possible later. Listed in `outputs/lw_fallback/lw_length_type_mismatch.csv` |
| b outside 2.5–3.5 for 6 taxa: *Aphia minuta* 3.55, *Syngnathus acus* 3.54, *Callionymus maculatus* 2.31, *Lesueurigobius friesii* 2.15, *Artediellus* 2.11, *Lumpenus* 2.09 | Rare, mostly elongate taxa, where low b is expected | Kept; listed in `outputs/lw_fallback/lw_b_outside_2.5_3.5.csv` |
| Taxa on genus or family fallback coefficients | 52 taxa in the lookup, 48 in the H1 hauls; 0.16% of individuals and 0.05% of B_obs in the H1 hauls; recorded per taxon in `fallback_level` | Kept; summarised in `outputs/lw_fallback/` |
| FishBase synonyms are not searched; matching uses WoRMS accepted names against FishBase valid names | All 220 taxa currently resolve | Re-check if the taxon list changes |
| Systematic over-prediction: B_pred > B_obs in 99.2% of H1 hauls (median ratio about 2.2) | Almost all hauls | \|r\| ≈ −r; signed-residual slopes reported alongside |
| Couce effort covers otter and beam trawls only (no seines or pelagic gear), is a reconstruction, and has rectangle-year resolution | All hauls | Interpreted as demersal towed-gear pressure at rectangle scale |
| DATRAS records are revised after resubmission, so downloads made at different times can differ | — | The analysis is pinned to the 9 Nov 2026 download (HL and HH); see `AUDIT.md` |
| FishGlob lacks 234 of the 10,406 kept hauls | 2.2% | FishGlob B_obs compared on the 10,172 shared hauls (`run_results_stats.R` section E) |
| EEoS solves that fail the constraint check | 5 hauls | Excluded and logged |

---

## 4 Run order and checkpoints

Run from the repository root in this order. Each step reads the previous step's outputs from `EEOS_OUTPUT_DIR` (default `outputs/`).

1. `Rscript pipeline/import_datras_hh.R`, then the HL import: HH and HL from the 9 Nov 2026 CSV.
2. `Rscript pipeline/build_lw_lookup.R`: FishBase 26.06 lookup (v3).
3. `Rscript pipeline/validate_haul_effort_alignment.R`: effort-alignment checks.
4. `Rscript pipeline/build_datras_state_variables.R`: S, N, E_raw, m_min, E and in-house B_obs.
5. `Rscript pipeline/build_eeos_predictions.R`: B_pred, residuals, failed-solve log.
6. H1: `run_h1_harte_baseline.R`, `run_h1_lne_reference.R`, `run_h1_null_model.R`, `run_pipeline_diagnostics.R`.
7. Effort: `import_couce_fishing_effort.R`, `build_h2_rectangle_panel.R`.
8. H2/H3 (with `Rscript --vanilla`): `run_h2h3_within_between.R` and `run_h2h3_phase_v2_refit.R` (intermediate steps: they prepare the analysis data; their `glmmTMB` random-intercept fits are not reported), then `run_h2h3_phase_v2_reporting.R` (primary CAR model, H2 and H3).
9. Robustness: subsampling, permutation, `build_knn_spatial_weights.R`, the spatial-lag scripts and `run_fp_weighting_sensitivity.R`, as listed in `CLAUDE.md`.
10. `Rscript pipeline/run_h1_measured_weight_check.R`: measured catch weight vs modelled B_obs.
11. Results statistics and length–weight summary: `Rscript --vanilla pipeline/run_results_stats.R` (includes the pooled FP_between / FP_within CAR slopes and the fitted lines the figures read, section G), `Rscript pipeline/run_lw_fallback_summary.R`.
12. v2-lookup run (H1 and the primary CAR model with the previous FishBase lookup, into `outputs/variants/B2_v2/`):

    ```bash
    export EEOS_LW_LOOKUP=v2 EEOS_OUTPUT_DIR=outputs/variants/B2_v2
    Rscript pipeline/build_datras_state_variables.R
    Rscript pipeline/build_eeos_predictions.R
    Rscript pipeline/run_h1_harte_baseline.R
    Rscript pipeline/import_couce_fishing_effort.R
    Rscript pipeline/build_h2_rectangle_panel.R
    Rscript --vanilla pipeline/run_h2h3_within_between.R
    Rscript --vanilla pipeline/run_h2h3_phase_v2_refit.R
    Rscript --vanilla pipeline/run_h2h3_phase_v2_reporting.R
    unset EEOS_LW_LOOKUP EEOS_OUTPUT_DIR
    ```

    Shared inputs (HL, HH, both lookups) are read from `outputs/`; everything else is read from and written to `EEOS_OUTPUT_DIR`, so the Couce import is re-run there too. `outputs/variants/` is not tracked in git, so a fresh clone must run this step; `run_lw_lookup_sensitivity.R` stops with a pointer here if the folder is missing.
13. `Rscript --vanilla pipeline/run_lw_lookup_sensitivity.R`: v3 vs v2 lookup (length–weight sensitivity, 2.4).
14. Figures: `for f in pipeline/figures/*.R; do Rscript "$f"; done` writes to `figures/` (PNG 300 dpi + PDF; Figures 2 and 3 keep the layout of the supervisor's example scripts, copied in):

    | Figure | Script (`pipeline/figures/`) | Content |
    | --- | --- | --- |
    | 1 | `fig1_eeos_biomass_predictions.R` | H1: ln B_pred, ln(E × m_min) and mean ln B_obs vs ln B_obs |
    | 2 | `fig2_spatial.R` | H2: maps of FP_between and haul-weighted mean \|residual\|; rectangle mean \|residual\| vs FP_between (size = hauls) with the pooled FP_between CAR line and 95% band |
    | 3 | `fig3_temporal.R` | H3: rectangle-year \|residual\| by year, filled by basin fishing pressure (mean ln(hours + 1) over the 158 rectangles); annual haul-weighted mean \|residual\| and fishing pressure of the typical rectangle (exp(basin mean ln(hours + 1)) − 1 hours), each as % change from its 1985–2015 mean on one axis, with policy-phase bands labelled by the FP_within CAR slope and p_bonf (significant phases tinted) |
    | S1 | `figS1_measured_vs_modelled.R` | Weighed catch vs modelled B_obs |
    | S2 | `figS2_h2_by_phase.R` | Rectangle × phase mean \|residual\| vs FP_between, phase-specific CAR lines |
    | S3 | `figS3_h3_by_phase.R` | Rectangle-year mean \|residual\| vs FP_within, phase-specific CAR lines |

    All lines, bands and slopes in Figures 2, 3, S2 and S3 come from the CAR models (`run_results_stats.R` section G), never from a plain regression; points and lines both use the absolute residual. Pooled models: FP_between `abs_residual ~ FP_between + FP_within * phase_v2 + adjacency(1 | stat_rec)`; FP_within `abs_residual ~ FP_between * phase_v2 + FP_within + adjacency(1 | stat_rec)` (REML, same data and adjacency as the primary model).
15. `testthat` suite: `Rscript pipeline/tests/run_all.R`.

| Checkpoint | Expected |
| --- | --- |
| HL rows / hauls, Q1 1985–2015 | 1,372,064 / 12,389 |
| HL → HH match | 100% |
| Hauls kept after effort alignment | 10,406 (C 8,771; R 1,543; P 92) |
| Fish taxa with coefficients | 220 (0 unresolved) |
| Hauls passing EEoS input filters | 10,404 |
| Hauls solved (H1 sample) | 10,399 |
| H2/H3 hauls / rectangles | 8,938 / 158 |
| FP_within mean per rectangle; cor(FP_between, FP_within) | 0; 0 |
| Tests | All pass except F-A11 |

---

## Sources

- Bell, A. & Jones, K. (2015). Explaining fixed effects: random effects modeling of time-series cross-sectional and panel data. *Political Science Research and Methods* 3, 133–153.
- Couce, E., Schratzberger, M. & Engelhard, G. H. (2020). Reconstructing three decades of total international trawling effort in the North Sea. *Earth System Science Data* 12, 373–386. Data: [doi:10.14466/CefasDataHub.61](https://doi.org/10.14466/CefasDataHub.61).
- Courtney, M. et al. (2011). [Errors in length-weight parameters at FishBase.org](https://www.nature.com/articles/npre.2011.5927.1). *Nature Precedings*.
- European Commission (1992). Council Regulation (EEC) No 3760/92 establishing a Community system for fisheries and aquaculture.
- European Commission (2002). Council Regulation (EC) No 2371/2002 on the conservation and sustainable exploitation of fisheries resources under the Common Fisheries Policy.
- European Union (2008). Directive 2008/56/EC (Marine Strategy Framework Directive).
- Froese, R. (2006). Cube law, condition factor and weight–length relationships. *Journal of Applied Ichthyology* 22, 241–253.
- Froese, R., Thorson, J. T. & Reyes, R. B. (2014). A Bayesian approach for estimating length–weight relationships in fishes. *Journal of Applied Ichthyology* 30, 78–85.
- Froese, R. & Pauly, D. (eds) (2026). FishBase, release 26.06. www.fishbase.org.
- Harte, J. (2011). *Maximum Entropy and Ecology.* Oxford University Press.
- Harte, J., Brush, M., Newman, E. A. & Umemura, K. (2022). An equation of state unifies diversity, productivity, abundance and biomass. *Communications Biology* 5, 874. [doi:10.1038/s42003-022-03817-8](https://doi.org/10.1038/s42003-022-03817-8). Code: [micbru/equation_of_state](https://github.com/micbru/equation_of_state).
- ICES (2014). [DATRAS FAQ for data users](https://www.ices.dk/data/Documents/DATRAS/DATRAS_FAQs.pdf), version 3.
- ICES (2020). Manual for the North Sea International Bottom Trawl Surveys. Series of ICES Survey Protocols SISP 10-IBTS 10, Rev. 11. [doi:10.17895/ices.pub.7562](https://doi.org/10.17895/ices.pub.7562).
- ICES (2022). International Bottom Trawl Survey Working Group (IBTSWG). *ICES Scientific Reports* 4:65, 183 pp. [doi:10.17895/ices.pub.20502828](https://doi.org/10.17895/ices.pub.20502828).
- ICES (2023). International Bottom Trawl Survey Working Group (IBTSWG). *ICES Scientific Reports* 5:80. [doi:10.17895/ices.pub.23743989](https://doi.org/10.17895/ices.pub.23743989).
- ICES (2025). International Bottom Trawl Survey Working Group (IBTSWG; outputs from 2024 meeting). *ICES Scientific Reports* 7:33.
- Maureaud, A. A. et al. (2024). FishGlob_data: an integrated dataset of fish biodiversity sampled with scientific bottom-trawl surveys. *Scientific Data* 11, 24.
