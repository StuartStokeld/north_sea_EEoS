# CLAUDE.md — North Sea EEoS project context

**GitHub:** https://github.com/StuartStokeld/north_sea_EEoS  
Run all commands from the repository root.  
**Default branch:** `main`  
**RStudio project:** `north_sea_eeos.Rproj`

Use this file as the primary briefing when working in this repo. Prefer it over scattered notes; for deeper detail follow the linked docs below.

---

## What this project is

Masters / PhD research testing the **Ecological Equation of State (EEoS / METE)** of Harte et al. (2022) on North Sea demersal fish from the **NS-IBTS Q1** survey (**1985–2015**).

Three hypotheses:

| ID | Question |
|----|----------|
| **H1** | Can EEoS predict haul-level biomass from state variables S, N, E (unfitted)? |
| **H2** | Do EEoS prediction failures correlate with fishing disturbance **spatially**? |
| **H3** | Do EEoS prediction failures correlate with fishing disturbance **temporally**? |

Core citation: Harte, J., Brush, J. M., Newman, E. A., & Umemura, K. (2022). *Communications Biology*, 5, 957.  
EEoS Python implementation: [micbru/equation_of_state](https://github.com/micbru/equation_of_state) (`biomass.py`), called from R via `reticulate`.

---

## Headline results (presented)

> **Current numbers: B2** (branch `fix/audit-data-definitions`, Nov 2026): effort-aligned exactly-30-min hauls,
> in-house B_obs (Σ raw count × a·L^b from DATRAS HL, the same rows and FishBase 26.06 table as E), H2/H3 response
> |ln B_obs − ln B_pred|. Full statistics with sources: `outputs/results_stats.md`. Interpretation pending
> supervisor sign-off; the narrative docs in `display_discussion/` still describe earlier runs.

**H1** (n = 10,399 hauls, 194 rectangles): EEoS does **not** predict absolute haul biomass on the strict 1:1 line,
but it tracks relative biomass closely. 1:1 log R² = **0.563** (productivity 1:1 baseline 0.400); Pearson r² = 0.982;
median B_pred/B_obs = **2.15** (99.2% of hauls over-predicted; the offset grows with biomass, 1.66× → 2.87× from the
lowest to the highest B_obs quartile); bias-removed R² = 0.941. Null (uniform ln B_obs): median log R² −1.43, p ≤ 0.001.
Measured-catch-weight check (38% of hauls reliable): weighed/modelled B_obs median 0.98, r² 0.99
(`outputs/h1_measured_weight_check/`).

**H2/H3** (one shared CAR model; n = 8,938 hauls, 158 rectangles; `phase_v2` 1985–1991 / 1992–2001 / 2002–2007 /
2008–2015): no single uniform disturbance signal. Bonferroni-significant: H2 FP_between 2008–2015 (+0.036,
p_bonf 0.008); H3 FP_within 1985–1991 (+0.029, p_bonf 0.004) and 2008–2015 (−0.023, p_bonf 0.011). Signs flip
across phases. Marginal R² ≈ **0.022**, conditional 0.297; CAR ρ = 0.131 sits at its upper bound (0.1317).

Earlier runs, for reference: pre-effort-fix H1 n = 12,069 (log R² −0.223, ~3.7–4.1× over-prediction), H2/H3
10,464 hauls; Branch A H1 n = 10,123 (log R² 0.655), H2/H3 8,665. Comparison: `outputs/effort_fix_comparison.md`.
The November 2026 audit and its effect on the results: `AUDIT.md` (full record in tag `audit-record-2026-11`).

Narrative one-pager: `display_discussion/One page read me.md`  
Live script / output list: `outputs/live_pipeline_run_log.md`  
Hypothesis notes: `display_discussion/H2_results_draft.md`, `H3_results_draft.md`  
(Blended-term interpretation archived: `exploratory/display_discussion/H2_H3_results_interpretation.md`)

---

## Repo layout

| Path | Role |
|------|------|
| `pipeline/` | **Live** H1 + H2/H3 scripts and helpers |
| `outputs/` | Live results (RDS, CSV, figures) + `live_pipeline_run_log.md` |
| `display_discussion/` | Design docs, results drafts, presentation figures |
| `pipeline/figures/` | Presentation-only figure scripts that read pipeline outputs (no analysis) |
| `figures/` | Manuscript figures (PNG + PDF, named by figure number); no scripts |
| `exploratory/` | **Superseded** work — do not treat as presented results |
| `H1_results/` | Shareable H1 package for supervisors |
| `supplementary/` | Legacy notebooks / one-off tools |
| `gis/` | ICES rectangle shapefiles, QGIS |
| `data/external/` | Couce fishing effort (CSV often gitignored) |
| `FishGlob_data/` | Local clone — **not fully in git** |
| `equation_of_state/` | Local clone of EEoS Python — **not fully in git** |
| `local_env_upload_28-7/` | Restore scripts + list of data missing from git |
| `AGENT_ONBOARDING.md` | Shorter agent clone/restore checklist |
| `AUDIT.md` | Summary of the Nov 2026 code and data audit (full record: tag `audit-record-2026-11`, PRs #1–#4) |
| `renv.lock` | R package lockfile |

Canonical live-script list: `outputs/live_pipeline_run_log.md`.

---

## Live pipeline (run from repo root)

### H1

```bash
# Shared inputs (all variants; rebuild only when the DATRAS download or the FishBase release changes):
# Rscript pipeline/import_datras_hl_from_csv.R --force   # HL from the single 9 Nov 2026 download
# Rscript pipeline/import_datras_hh.R --force            # HH from the same download
# Rscript pipeline/build_lw_lookup.R                     # outputs/fishbase_lw_lookup_v3.csv (FishBase 26.06; network)
# Rscript pipeline/validate_haul_effort_alignment.R  # effort-alignment checks (writes outputs/datras_effort_validation/)
Rscript pipeline/build_datras_state_variables.R
Rscript pipeline/build_eeos_predictions.R
Rscript pipeline/run_h1_harte_baseline.R
Rscript pipeline/run_h1_lne_reference.R
Rscript pipeline/run_h1_null_model.R
Rscript pipeline/run_pipeline_diagnostics.R
Rscript pipeline/run_h1_measured_weight_check.R   # weighed catch vs modelled B_obs (needs the raw DATRAS CSV)
```

### H2/H3 primary + methods robustness

```bash
Rscript pipeline/import_couce_fishing_effort.R
Rscript pipeline/build_h2_rectangle_panel.R
Rscript --vanilla pipeline/run_h2h3_within_between.R       # intermediate: data, FP decomposition, CAR adjacency
Rscript --vanilla pipeline/run_h2h3_phase_v2_refit.R       # intermediate: phase_v2 data (primary_model_v2.rds)
Rscript --vanilla pipeline/run_h2h3_phase_v2_reporting.R   # PRIMARY CAR (H2 + H3) + effects/figures
Rscript --vanilla pipeline/run_h2h3_h2_multiplicity_subsampling.R
Rscript --vanilla pipeline/permutation_bootstrap_FP_between_CAR.R
Rscript --vanilla pipeline/run_h2h3_rectangle_subsampling_car_refit.R
Rscript --vanilla pipeline/build_knn_spatial_weights.R
Rscript --vanilla pipeline/run_h2h3_spec_a_car_identifiability.R
Rscript --vanilla pipeline/permutation_bootstrap_FP_between_CAR_spec_a.R
Rscript --vanilla pipeline/run_fp_weighting_sensitivity.R   # Table S6: year- vs haul-weighted FP_between
```

### Results statistics and length–weight checks (after H1 and H2/H3)

1. `Rscript --vanilla pipeline/run_results_stats.R`: statistics no other script writes, plus the figure inputs (pooled
   FP_between / FP_within CAR slopes and fitted lines, section G) → `outputs/results_stats/`.
2. `Rscript pipeline/run_lw_fallback_summary.R`: fallback / length-type / b-range summary → `outputs/lw_fallback/`.
3. **v2-lookup run** (H1 + primary CAR model with the previous FishBase lookup) → `outputs/variants/B2_v2/`:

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

   Shared inputs (HL, HH, both lookups) are read from `outputs/`; everything else is read from and written to
   `EEOS_OUTPUT_DIR`, so the Couce import is re-run there too. `outputs/variants/` is not tracked in git, so a fresh
   clone must run this step; `run_lw_lookup_sensitivity.R` stops with a pointer here if the folder is missing.
4. `Rscript --vanilla pipeline/run_lw_lookup_sensitivity.R`: v3 vs v2 lookup → `outputs/lw_lookup_sensitivity/`
   (reads `outputs/` and `outputs/variants/B2_v2/`; override the latter with `EEOS_LW_SENS_DIR`).

### Figures (after the pipeline)

`pipeline/figures/` holds presentation-only scripts: they read pipeline outputs, do no analysis, and write PNG
(300 dpi) and PDF to `figures/`, named by figure number.

```bash
for f in pipeline/figures/*.R; do Rscript "$f"; done
```

| Figure | Script | Input | Output |
|---|---|---|---|
| 1 | `pipeline/figures/fig1_eeos_biomass_predictions.R`: ln B_pred (EEoS), ln(E × m_min) (metabolism alone) and mean ln B_obs vs ln B_obs; titles give 1:1 R², Pearson r² and bias = mean(ln B_obs − ln B_pred) | `outputs/haul_eeos_predictions.rds` | `figures/fig1.png`, `fig1.pdf` |
| 2 | `pipeline/figures/fig2_spatial.R` (adapted from the supervisor's `04_spatial_...R`): (A) map of FP_between, (B) map of haul-weighted mean \|residual\|, (C) rectangle mean \|residual\| vs FP_between (size = hauls, fill = FP_between) with the pooled FP_between CAR line and 95% band; title gives CAR slope and p | `outputs/results_stats/G_*.csv` | `figures/fig2.png`, `fig2.pdf` |
| 3 | `pipeline/figures/fig3_temporal.R` (adapted from the supervisor's `03_temporal_...R`): (A) rectangle-year mean \|residual\| by year (jitter + boxplots) filled by basin fishing pressure, (B) annual haul-weighted mean \|residual\| and fishing pressure of the typical rectangle (exp(basin mean ln(hours + 1)) − 1 hours), each as % change from its 1985–2015 mean on one axis, policy-phase bands labelled with the FP_within CAR slope and p_bonf (significant phases tinted) | `outputs/results_stats/G_*.csv`, `outputs/phase_v2_fp_slopes_by_phase.csv` | `figures/fig3.png`, `fig3.pdf` |
| S1 | `pipeline/figures/figS1_measured_vs_modelled.R`: weighed catch vs modelled B_obs | `outputs/h1_measured_weight_check/per_haul.csv` | `figures/figS1.png`, `figS1.pdf` |
| S2 | `pipeline/figures/figS2_h2_by_phase.R`: rectangle × phase mean \|residual\| vs FP_between, phase-specific CAR line and 95% band per phase | as 3 | `figures/figS2.png`, `figS2.pdf` |
| S3 | `pipeline/figures/figS3_h3_by_phase.R`: rectangle-year mean \|residual\| vs FP_within, phase-specific CAR line and 95% band per phase | as 3 | `figures/figS3.png`, `figS3.pdf` |

Figures 2, 3, S2 and S3 share `pipeline/figures/R/fig_style.R` (inputs, highlight colours) and read only pipeline
outputs: every line, band and slope comes from the CAR models (`run_results_stats.R` section G: pooled FP_between and
FP_within slopes, fitted lines, trawling hours and basin fishing pressure, per-haul analysis set). Figures 2 and 3 keep
the supervisor's look (`theme_bw`, RdYlBu / YlOrRd); the plotting code is copied in, not sourced from the untracked
`example_scripts 2/`. Bonferroni-significant phases are tinted with #D55E00. Basin fishing pressure = mean
ln(hours + 1) over the 158 rectangles per year (a rectangle-year without a Couce record counts as 0 hours). Run
`run_results_stats.R` first.

Variants (Branch B, `fix/audit-data-definitions`): set before every script of a run.

| Variable | Values | Meaning |
|---|---|---|
| `EEOS_BOBS_SOURCE` | `inhouse` (default) / `fishglob` | B_obs = Σ raw count × a·L^b from DATRAS HL (same bins, species pool, midpoints, DataType conversion and LW table as E; stat_rec from HH) / FishGlob B_obs with NA taxon weights filled from lengths × FishGlob LW |
| `EEOS_HAUL_SET` | `all` (default) / `fishglob_matched` | in-house only: restrict to hauls that FishGlob also has |
| `EEOS_LW_LOOKUP` | `v3` (default) / `v2` | FishBase 26.06 lookup / May 2026 lookup (sensitivity) |
| `EEOS_OUTPUT_DIR` | unset = `outputs/` | per-variant output folder (e.g. `outputs/variants/B2_v2`); shared inputs are always read from `outputs/` |

Primary H2/H3: **one shared CAR model** for both hypotheses,
`abs_residual ~ FP_between * phase_v2 + FP_within * phase_v2 + adjacency(1|stat_rec)` (REML, spaMM; `abs_residual` =
|ln B_obs − ln B_pred|; signed `residual` before the audit fixes, branch `fix/audit-code-bugs`). H2 = the phase-specific
FP_between slopes, H3 = the phase-specific FP_within slopes, Bonferroni ×4 within each family.
The glmmTMB random-intercept `(1|stat_rec)` fits in `run_h2h3_within_between.R` and `run_h2h3_phase_v2_refit.R` are
intermediate steps only (they carry the analysis data forward); their slopes are not reported.
CAR fit and slopes: `outputs/phase_v2_reporting_model_objects.rds`; analysis data: `outputs/primary_model_v2.rds`.
Full table: `pipeline/README.md`.
`run_h2h3_rectangle_subsampling_refit.R` (rectangle subsampling of the glmmTMB random-intercept model) was removed in Dec 2026 (recoverable from git history). Rectangle subsampling is reported from the CAR model only (`run_h2h3_rectangle_subsampling_car_refit.R`).

Archived (SEM, Spec B, RE Spec A, anisotropy, etc.): `exploratory/`.

---

## Key scientific conventions

| Concept | Convention |
|---------|------------|
| Primary residual (H1) | `log(B_obs) - log(B_pred)`; the H2/H3 response is its absolute value |
| Primary R² | `log_r2()` = 1 − SS_res/SS_tot (**can be negative**); not `cor(log B)²` |
| `B_obs`, `B_pred` | grams |
| `E` | normalised metabolic rate `E_raw / m_min^0.75` |
| Headline productivity baseline | `E_calibrated = E × m_min` (not raw `E_raw`) |
| Survey | NS-IBTS Q1, years 1985–2015 |
| Haul selection (effort alignment) | DATRAS HL joined to HH haul records; keep `HaulVal == "V"`, DataType C/R/P/S, and **`HaulDur == 30` exactly (primary)**. Sensitivity: 26–34 min (`EEOS_HAUL_DUR_MIN=26 EEOS_HAUL_DUR_MAX=34`). Constants in `pipeline/R/datras_constants.R` |
| Count conversion | Raw count per length bin = `HLNoAtLngt × SubFactor × f`, `f = HaulDur/60` for DataType C (counts reported per hour; SubFactor = 1), `f = 1` for R/P/S. No rescaling to a common duration (S cannot be rescaled). B2 `B_obs` = Σ raw count × a·L^b from the same bins (FishGlob raw haul weight only with `EEOS_BOBS_SOURCE=fishglob`, not run for the reported results; FishGlob B_obs is compared on the shared hauls in `run_results_stats.R` section E) |
| Sample sizes (B2, exactly 30 min) | H1 **10,399** hauls (C 8,767 / R 1,540 / P 92), 194 rectangles; H2/H3 **8,938** hauls, 158 rectangles. Branch A: 10,123 / 8,665. 26–34 sensitivity (before the audit fixes, not re-run): 11,027 / 9,482. Pre-fix: 12,069 / 10,464 |
| Fishing pressure | Couce et al. rectangle-year trawling hours |
| H2 term | `FP_between` — rectangle long-run mean fishing pressure |
| H3 term | `FP_within` — year deviation from that rectangle’s mean |
| Phases (current primary / `phase_v2`) | Policy-anchored: 1992, 2002, 2008 (1985–1991 / 1992–2001 / 2002–2007 / 2008–2015) |
| Phases (original / `phase`) | Data-driven structural breaks at 1989, 2001, 2008 |

Median `B_pred/B_obs` > 1 means systematic scale offset (EEoS over-predicts), not a unit bug.

### DATRAS haul effort (DataType and duration) — decision and sources

DATRAS HL counts are numbers **per hour** for DataType C but numbers per haul (raise by SubFactor) for
R/P/S, and NS-IBTS tows are nominally 30 min, with ~60-min Scottish tows to 1998. Before Nov 2026 the
pipeline used C counts as raw counts (~2× N and E for 30-min tows) against raw FishGlob biomass. The fix
aligns HL to HH, converts C counts back to the haul, and (supervisor decision, 10 Nov 2026) keeps only
hauls of exactly 30 min; 26–34 min is the sensitivity run. Sources:

- ICES. 2020. *Manual for the North Sea International Bottom Trawl Surveys.* Series of ICES Survey
  Protocols SISP 10-IBTS 10, Revision 11. 102 pp. https://doi.org/10.17895/ices.pub.7562
  (§2.5.4 tow duration; Annex 2 survey history, incl. 60-min Scottish tows).
- ICES DATRAS FAQ For Data Users, version 3 (August 2014).
  https://www.ices.dk/data/Documents/DATRAS/DATRAS_FAQs.pdf (DataType R/S/C definitions; for C,
  HLNoAtLngt is adjusted to one hour of catching and SubFactor = 1).
- ICES DATRAS, IBTS index calculation procedure.
  https://www.ices.dk/data/Documents/DATRAS/Indices_Calculation_Steps_IBTS.pdf (non-C counts × 60/HaulDuration).
- DATRAS documentation index: https://www.ices.dk/data/data-portals/Pages/DATRAS-Docs.aspx
- FishGlob `cleaning_codes/get_datras.R` (Maureaud et al. 2024, *Scientific Data* 11, 24): C counts and
  weights × HaulDur/60 back to the haul — so `B_obs` is the raw haul weight.

DataType P: the current FishGlob `get_datras.R` excludes DataType P, but our local FishGlob build
includes the 92 P hauls (likely predating their resubmission as P); their biomass ratio (0.87) is
consistent with raw haul weight, so they are kept.

Code: `pipeline/R/datras_hh_helpers.R` (`align_hl_to_hh()`), `pipeline/R/datras_constants.R`.
Validation: `pipeline/validate_haul_effort_alignment.R` → `outputs/datras_effort_validation/`
(100% HL→HH match; median DATRAS-implied biomass / `B_obs` after conversion C 0.89, R 0.91, P 0.87).

---

## Conceptual framing agents must respect

Two failure modes for METE/EEoS at haul level:

1. **Disturbance (sought signal):** fishing alters community structure so S, N, E no longer match METE assumptions.
2. **Catchability / unrepresentative hauls (confound):** hauls under-sample standing biomass or capture “big shoals” that violate METE aggregation assumptions.

Do not apply catchability corrections as primary inference without careful justification — they can erase or invent the disturbance signal. Dominance / size-CV explorations are **diagnostics**, not corrections applied to the live H2/H3 model.

See: `display_discussion/Methods_note_for_discussion.md`.

---

## Data not in GitHub

Restore helper:

```bash
bash local_env_upload_28-7/download_scripts/download_all.sh
```

| Dependency | In git? |
|------------|---------|
| `outputs/datras_hl_raw.rds` | Yes (~3.8 MB) — H1 can start here |
| `outputs/datras_hh_raw.rds` | Yes — HH haul records (HaulDur, DataType, HaulVal) for effort alignment; rebuilt by `pipeline/import_datras_hh.R` |
| Raw ICES DATRAS CSV (HH + HL blocks, ~251 MB) | No — never commit |
| `FishGlob_data/.../NS-IBTS_clean.RData` | No — clone/restore |
| `equation_of_state/biomass.py` | No — clone/restore |
| Couce fishing CSV | No (often gitignored) |
| `renv.lock` | Yes — `renv::restore()` |
| `.venv` | No — recreate from `local_env_upload_28-7/python_requirements.txt` |

Details: `local_env_upload_28-7/README.md`.

---

## Analysis status (as of Nov 2026)

| Workstream | Status |
|------------|--------|
| DATRAS DataType / haul-duration fix | Done (exactly 30 min primary); 26–34 sensitivity not re-run after the audit fixes — `outputs/effort_fix_comparison.md` |
| Audit fixes A (code) + B (data definitions, B2) | Full pipeline re-run on B2 into `outputs/` (Nov 2026); PRs open, awaiting supervisor sign-off — `AUDIT.md`, `outputs/results_stats.md` |
| H1 haul-level EEoS | Re-run on B2; interpretation pending (Figures 1–3 and S1–S3 drawn from B2, Dec 2026) |
| H2 rectangle SEM (earlier) | Complete; fishing not robust after spatial correction; biomass confound documented |
| H2/H3 within-between (primary) | Re-run on B2; interpretation pending (ρ at its upper bound) |
| Zone schemes / blended-term + GAM | Superseded → `exploratory/` |

---

## Agent conventions

1. Run scripts from **repo root**: `Rscript pipeline/...`
2. Treat `outputs/live_pipeline_run_log.md` + `pipeline/` as source of truth for presented work.
3. Do **not** present `exploratory/` as current results.
4. Prefer editing live scripts/docs over resurrecting superseded paths.
5. Do not delete git history; reorganize visibility only.
6. Python EEoS lives in `equation_of_state/biomass.py`; R orchestration in `pipeline/`.
7. When changing H2/H3 inference, update `display_discussion/` drafts and the live run log if script roles change.

---

## Best reading order for a new session

1. This file (`CLAUDE.md`)
2. `display_discussion/One page read me.md`
3. `outputs/live_pipeline_run_log.md`
4. `pipeline/README.md` (if running or editing code)
5. `display_discussion/H2_H3_methods_detailed.md`
6. `AGENT_ONBOARDING.md` (clone/restore specifics)

---

## Related external repos

| Repo | URL |
|------|-----|
| **This project** | https://github.com/StuartStokeld/north_sea_EEoS |
| EEoS implementation | https://github.com/micbru/equation_of_state |
