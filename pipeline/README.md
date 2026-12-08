# North Sea EEoS — analysis pipeline

PhD research testing whether the Ecological Equation of State (EEoS) predicts
community biomass at haul level in NS-IBTS Q1 (1985–2015), and whether fishing
pressure explains EEoS residuals spatially (H2) and temporally (H3).

**EEoS:** [micbru/equation_of_state](https://github.com/micbru/equation_of_state)
(`biomass.py`), called from R via `reticulate`.

**Live vs exploratory:** This folder is the **live** pipeline only.
Run log / model list: [`../outputs/live_pipeline_run_log.md`](../outputs/live_pipeline_run_log.md).
Archived scripts/outputs: [`../exploratory/`](../exploratory/).

---

## Prerequisites

- R (4.4+) with `renv` — open `north_sea_eeos.Rproj` and restore packages
- Python 3 with `numpy`, `scipy`, `pandas` — `.venv/` at repo root
- Run all scripts from the **repo root**

---

## Required data

| Path | Description |
|------|-------------|
| `FishGlob_data/outputs/Cleaned_data/NS-IBTS_clean.RData` | FishGlob B_obs (`EEOS_BOBS_SOURCE=fishglob`) and the FishGlob-matched haul set |
| `outputs/datras_hl_raw.rds` | DATRAS HL from the 9 Nov 2026 download (`import_datras_hl_from_csv.R --force`); keeps SpeciesSex / SpeciesCategory |
| `outputs/datras_hh_raw.rds` | DATRAS HH haul records: HaulDur, DataType, HaulVal (`import_datras_hh.R`; from the ICES CSV, fallback `icesDatras`) |
| `outputs/fishbase_lw_lookup_v3.csv` | Length–weight parameters, FishBase 26.06 (`build_lw_lookup.R`; primary) |
| `outputs/fishbase_lw_lookup_v2.csv` | Length–weight parameters, May 2026 notebook (`EEOS_LW_LOOKUP=v2` sensitivity) |
| `outputs/fishbase_lw_worms_cache.csv` | WoRMS records cached by `build_lw_lookup.R` |
| `equation_of_state/` | Cloned EEoS repo |
| `data/external/couce_trawling_effort/...REVIEW_v2.csv` | Couce fishing hours |
| `gis/ICES_rectangles/ICES_Statistical_Rectangles_Eco.shp` | Rectangle geometry |

---

## Live pipeline — run in order

### H1

| Step | Script | Main outputs |
|------|--------|--------------|
| −2 | `import_datras_hl_from_csv.R --force`, `import_datras_hh.R --force` (only when the download changes) | `datras_hl_raw.rds`, `datras_hh_raw.rds` (shared by all variants) |
| −1 | `build_lw_lookup.R` (only when the FishBase release or HL taxa change; network) | `fishbase_lw_lookup_v3.csv` (shared) |
| −1′ | `validate_haul_effort_alignment.R` (optional check) | `datras_effort_validation/` |
| 0 | `build_datras_state_variables.R` | `datras_haul_state.rds`, `datras_haul_E.rds`, `datras_effort_alignment_summary.csv`, `datras_effort_raw_count_check.csv` |
| 1 | `build_eeos_predictions.R` | `haul_state_variables.rds`, `haul_eeos_predictions.rds`, `h1_bobs_source_summary.csv` (+ `h1_fishglob_fill_by_haul.csv` for `fishglob`) |
| 2a | `run_h1_harte_baseline.R` | `h1_harte_baseline_metrics.csv`, `h1_fig2_leverage_hauls.csv` |
| 2a′ | `run_h1_presentation_figures.R` | `figures/h1_presentation_*.png` — **stale** (not re-run after DataType fix) |
| 2b | `run_h1_lne_reference.R` | `h1_model_comparison.csv`, `h1_lne_coefficients.csv` |
| 3 | `run_h1_null_model.R` | `null_summary.rds`, `null_distribution_summary.csv` |
| 4 | `run_h1_measured_weight_check.R` | `h1_measured_weight_check/` (`summary.csv`, `h1_metrics.csv`, `per_haul.csv`, `country_year_blocks.csv`): weighed catch (`CatCatchWgt`) vs modelled B_obs, ×10 / ×100 unit flags; needs the raw 9 Nov DATRAS CSV |
| — | `explore_h1_catchability_scaling.R` | `h1_catchability_*.csv` — **stale** |
| — | `explore_h1_haul_dominance.R` / `explore_h1_dominance_partial_r2.R` | `h1_dominance_*.csv` — **stale** (`explore_h1_haul_dominance.R` still builds counts from unaligned HL) |
| — | `run_h1_dropout_diagnosis.R` / `run_pipeline_diagnostics.R` | dropout / audit tables |

```bash
Rscript pipeline/build_datras_state_variables.R
Rscript pipeline/build_eeos_predictions.R
Rscript pipeline/run_h1_harte_baseline.R
Rscript pipeline/run_h1_lne_reference.R
Rscript pipeline/run_h1_null_model.R
Rscript pipeline/run_h1_measured_weight_check.R
```

### H2/H3 inputs → primary → robustness

| Step | Script | Main outputs |
|------|--------|--------------|
| H2a | `import_couce_fishing_effort.R` | `h2_couce_rectangle_effort.rds` |
| H2b | `build_h2_rectangle_panel.R` | `h2_rectangle_panel.rds` |
| WB0 | `run_h2h3_within_between.R` | `h2h3_wb_model_objects.rds`, `h2h3_car_adjacency.rds` (intermediate) |
| P1 | `run_h2h3_phase_v2_refit.R` | `primary_model_v2.rds` (intermediate: phase_v2 data; its glmmTMB fit is not reported) |
| P2 | `run_h2h3_phase_v2_reporting.R` | CAR / H2+H3 slopes, proportional effects, figs |
| P2′ | `run_h2h3_car_reporting_diagnostics.R` | CAR LOO influence, R², signed vs unsigned audit (does not refit primary) — **stale** |
| R1 | `run_h2h3_h2_multiplicity_subsampling.R` | H2 + H3 Bonferroni |
| R2 | `permutation_bootstrap_FP_between_CAR.R` | CAR spatial permutation |
| R3′ | `run_h2h3_rectangle_subsampling_car_refit.R` | CAR subsample (H2 + H3) |
| S1 | `build_knn_spatial_weights.R` | `knn_listw_k4.rds` |
| S2 | `run_h2h3_spec_a_car_identifiability.R` | `primary_model_v2_spec_a_car.rds` |
| S3 | `permutation_bootstrap_FP_between_CAR_spec_a.R` | Spec A permutation |
| S4 | `run_fp_weighting_sensitivity.R` | `fp_weighting_sensitivity/`: year- vs haul-weighted FP_between, CAR refit (Table S6) |

```bash
Rscript pipeline/import_couce_fishing_effort.R
Rscript pipeline/build_h2_rectangle_panel.R
Rscript --vanilla pipeline/run_h2h3_within_between.R
Rscript --vanilla pipeline/run_h2h3_phase_v2_refit.R
Rscript --vanilla pipeline/run_h2h3_phase_v2_reporting.R
Rscript --vanilla pipeline/run_h2h3_car_reporting_diagnostics.R
Rscript --vanilla pipeline/run_h2h3_h2_multiplicity_subsampling.R
Rscript --vanilla pipeline/permutation_bootstrap_FP_between_CAR.R
Rscript --vanilla pipeline/run_h2h3_rectangle_subsampling_car_refit.R
Rscript --vanilla pipeline/build_knn_spatial_weights.R
Rscript --vanilla pipeline/run_h2h3_spec_a_car_identifiability.R
Rscript --vanilla pipeline/permutation_bootstrap_FP_between_CAR_spec_a.R
Rscript --vanilla pipeline/run_fp_weighting_sensitivity.R
```

Use `Rscript --vanilla` for glmmTMB / spaMM scripts.

### Results statistics and length–weight checks (after H1 and H2/H3)

| Step | Script | Main outputs |
|------|--------|--------------|
| RS | `run_results_stats.R` | `results_stats/`: sample, H1 metrics not in `h1_model_comparison.csv` (Pearson r, bias, bias-removed R², ratio by B_obs quartile), CAR ρ / variance components / R², signed vs absolute slopes, subsampling sign + p < 0.05, spatial-lag Wald p, FishGlob B_obs comparison (section E); figure inputs (section G): pooled FP_between (stored fit) and pooled FP_within (one CAR fit) slopes, CAR fitted lines with 95% bands, trawling hours per year, per-haul H2/H3 set. Cited in `outputs/results_stats.md` |
| LW1 | `run_lw_fallback_summary.R` | `lw_fallback/`: genus / family fallback share, length-type mismatches (F-A11), b outside 2.5–3.5 |
| LW2 | v2-lookup run (commands below) | `variants/B2_v2/`: H1 and the primary CAR model with `EEOS_LW_LOOKUP=v2` |
| LW3 | `run_lw_lookup_sensitivity.R` | `lw_lookup_sensitivity/`: v3 vs v2 lookup (H1 metrics, CAR slopes, B_pred ratio and share within ±5%) |

```bash
# RS, LW1
Rscript --vanilla pipeline/run_results_stats.R
Rscript pipeline/run_lw_fallback_summary.R
# LW2: v2-lookup run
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
# LW3
Rscript --vanilla pipeline/run_lw_lookup_sensitivity.R
```

Shared inputs (HL, HH, both lookups) are read from `outputs/`; everything else is read from and written to
`EEOS_OUTPUT_DIR`, so the Couce import is re-run there too. `outputs/variants/` is not tracked in git, so a fresh
clone must run this step; `run_lw_lookup_sensitivity.R` stops with a pointer here if the folder is missing.

### Figures (after the pipeline)

`pipeline/figures/` holds presentation-only scripts: they read pipeline outputs, do no analysis, and write PNG
(300 dpi) and PDF to `figures/` (repo root), named by figure number. Override the folder with `FIGURE_OUT_DIR`.

```bash
for f in pipeline/figures/*.R; do Rscript "$f"; done
```

| Figure | Script | Input | Output |
|---|---|---|---|
| 1 | `figures/fig1_eeos_biomass_predictions.R` | `outputs/haul_eeos_predictions.rds` | `figures/fig1.png`, `fig1.pdf` |
| 2 | `figures/fig2_spatial.R`: maps of FP_between and mean \|residual\|; rectangle mean \|residual\| vs FP_between with the pooled FP_between CAR line and 95% band | `outputs/results_stats/G_*.csv` | `figures/fig2.png`, `fig2.pdf` |
| 3 | `figures/fig3_temporal.R`: rectangle-year \|residual\| by year filled by basin fishing pressure; annual \|residual\| and typical-rectangle fishing hours as % change from their 1985–2015 means with phase bands labelled by the FP_within CAR slopes | as 2 + `outputs/phase_v2_fp_slopes_by_phase.csv` | `figures/fig3.png`, `fig3.pdf` |
| S1 | `figures/figS1_measured_vs_modelled.R` | `outputs/h1_measured_weight_check/per_haul.csv` | `figures/figS1.png`, `figS1.pdf` |
| S2 | `figures/figS2_h2_by_phase.R`: rectangle × phase mean \|residual\| vs FP_between, phase CAR lines | as 3 | `figures/figS2.png`, `figS2.pdf` |
| S3 | `figures/figS3_h3_by_phase.R`: rectangle-year mean \|residual\| vs FP_within, phase CAR lines | as 3 | `figures/figS3.png`, `figS3.pdf` |

Script paths are relative to `pipeline/`. Figures 2, 3, S2 and S3 share `figures/R/fig_style.R` and need
`run_results_stats.R` (section G) first; all their lines, bands and slopes come from the CAR models.

**Stale after the DataType fix:** scripts marked **stale** above (and `fig_state_variable_distributions.R`)
were not re-run on branch `fix/haul-effort-datatype`; their outputs still describe the pre-fix haul set.
See `../outputs/live_pipeline_run_log.md`.

`run_h2h3_rectangle_subsampling_refit.R` (rectangle subsampling of the glmmTMB random-intercept model) was removed in Dec 2026 (recoverable from git history). Rectangle subsampling is reported from the CAR model only (`run_h2h3_rectangle_subsampling_car_refit.R`).

**Primary formula (`phase_v2`):**
`abs_residual ~ FP_between * phase_v2 + FP_within * phase_v2 + adjacency(1 | stat_rec)`
(CAR; H2 and H3), with `abs_residual = |ln B_obs − ln B_pred|` (audit fix F-A5, `fix/audit-code-bugs`; signed
`residual` before). One shared CAR model for H2 and H3; the glmmTMB `(1 | stat_rec)` fits in `run_h2h3_within_between.R` / `run_h2h3_phase_v2_refit.R` are intermediate steps only, not reported. Phases: 1985–1991 / 1992–2001 /
2002–2007 / 2008–2015.

---

## Shared R helpers (live)

| File | Contents |
|------|----------|
| `R/h1_*.R` | H1 metrics, join, null, dominance, Harte, ln(E) |
| `R/datras_*.R` | DATRAS import / state |
| `R/h2_common.R`, `h2_couce_helpers.R`, `h2_panel_helpers.R` | H2 inputs |
| `R/h2_spatial_helpers.R`, `h2h3_spatial_autocorr_helpers.R` | Weights / Moran helpers (Spec A) |
| `R/h2h3_within_between_helpers.R` | FP_between / FP_within |
| `R/h2h3_feasibility_helpers.R`, `h2h3_results_helpers.R` | Phase factor, CAR slopes |
| `R/h2h3_knn_spatial_helpers.R` | Spec A k-NN lag |

---

## Key conventions

| Variable | Notes |
|----------|--------|
| Haul selection | HL aligned to HH: `HaulVal == "V"`, DataType C/R/P/S, `HaulDur == 30` (primary). Sensitivity 26–34 min via `EEOS_HAUL_DUR_MIN` / `EEOS_HAUL_DUR_MAX` |
| Raw counts | `HLNoAtLngt × SubFactor × f`; `f = HaulDur/60` for DataType C (per-hour counts), 1 for R/P/S. No duration rescaling; `B_obs` unchanged |
| Hybrid / mean-length build | Disabled (cannot be effort-aligned); the state build stops if HL is incomplete |
| H1 residual | `log(B_obs) − log(B_pred)` (signed; H1 metrics) |
| H2/H3 response | `abs_residual` = \|ln B_obs − ln B_pred\| (F-A5) |
| EEoS solve check | max \|relative METE constraint deviation\| ≤ 0.05, else the haul goes to `eeos_failed_hauls.rds` (F-A16) |
| Length midpoints | ICES LngtCode: "." (1 mm, mm) +0.5 mm; "0" (0.5 cm, mm) +2.5 mm; "1" (cm) +0.5 cm; "5" (5 cm, cm) +2.5 cm (F-A1/A2) |
| CAR adjacency | Built by `run_h2h3_within_between.R` → `outputs/h2h3_car_adjacency.rds` (queen, binary; F-B13) |
| Primary R² (H1) | `log_r2()` = 1 − SS_res/SS_tot (can be negative) |
| Productivity baseline | `E × m_min` (unfitted) |
| H2 term | `FP_between` — rectangle long-run mean log(hours+1) |
| H3 term | `FP_within` — year deviation from that mean |
| Phases | Policy-anchored `phase_v2` (1992 / 2002 / 2008) |

---

## Citation

Harte, J., Brush, J. M., Newman, E. A., & Umemura, K. (2022). An equation of state
unifies biodiversity, ecosystem functioning, and biomass in ecosystems.
*Communications Biology*, 5, 957.

DataType / haul-duration handling: ICES (2020) NS-IBTS manual, SISP 10-IBTS 10 Rev. 11
(https://doi.org/10.17895/ices.pub.7562; §2.5.4, Annex 2); ICES DATRAS FAQ For Data Users v3, 2014
(https://www.ices.dk/data/Documents/DATRAS/DATRAS_FAQs.pdf; C = adjusted to one hour, SubFactor = 1);
ICES DATRAS IBTS index calculation procedure
(https://www.ices.dk/data/Documents/DATRAS/Indices_Calculation_Steps_IBTS.pdf; non-C × 60/HaulDuration);
FishGlob `cleaning_codes/get_datras.R` (Maureaud et al. 2024,
*Scientific Data* 11, 24). Details: `../CLAUDE.md` (Key scientific conventions).

## Variants (B_obs source, lookup, output folder)

Set the same environment variables for every script of a run. Each variant writes to its own folder, so
variants can run in parallel; shared inputs (HL/HH RDS, LW lookups) are always read from `outputs/`.

```bash
# B2, primary (defaults): in-house B_obs, v3 lookup, outputs/
# B1, FishGlob B_obs sensitivity:
EEOS_BOBS_SOURCE=fishglob EEOS_OUTPUT_DIR=outputs/variants/B1 Rscript pipeline/build_datras_state_variables.R  # etc.
# B2 on the FishGlob-matched hauls:
EEOS_HAUL_SET=fishglob_matched EEOS_OUTPUT_DIR=outputs/variants/B2_matched Rscript ...
# B2 with the old lookup:
EEOS_LW_LOOKUP=v2 EEOS_OUTPUT_DIR=outputs/variants/B2_lookup_v2 Rscript ...
```

## Tests

Run the whole suite from the repo root (needs `testthat`; about 2.5 minutes):

```bash
Rscript pipeline/tests/run_all.R                     # fast tests
EEOS_SLOW_TESTS=1 Rscript pipeline/tests/run_all.R   # + slow tests (raw ICES CSV checks, solver check on all hauls)
```

- **Layout.** Tests live in `pipeline/tests/testthat/`: input contracts (`test-contracts-*.R`), hand-computed
  units (`test-units-hand.R`), the EEoS solver incl. the 42-community golden test (`test-eeos-solver.R`),
  pipeline integrity and provenance (`test-integrity.R`) and metamorphic checks (`test-metamorphic.R`).
- **Inputs.** The suite needs the committed `outputs/`, plus the local FishGlob RData and `equation_of_state/`.
  Tests skip cleanly when an input is missing.
- **Expected failures.** Tests tagged `[F-..]` encode audit findings (`../AUDIT.md`; full findings table in tag
  `audit-record-2026-11`) and fail until those findings are fixed. The only one still open is
  F-A11, a logged limitation. `run_all.R` lists any untagged failure separately as a regression. It exits with status 1
  if anything fails.
- **Mutation testing and the static dependency graph** were run during the audit; their scripts and reports are in
  tag `audit-record-2026-11`. The provenance tests in `test-integrity.R` build the dependency graph live
  (`helper-depgraph.R`).

