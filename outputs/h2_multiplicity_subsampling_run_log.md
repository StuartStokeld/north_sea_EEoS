# H2 / H3 multiplicity + H2/H3 residual sub-sampling — run log

Part A: Bonferroni correction on two separate m = 4 families — H2 (`FP_between` from CAR) and H3 (`FP_within` from CAR). Families are kept apart because they test distinct disturbance pathways (spatial vs temporal), not pooled to m = 8. Part B: keep 80% of rectangles per phase × 1000 iterations; recompute IQR contrast via OLS on existing EEoS residuals (no mixed-model refit).

## Session
sessionInfo written to: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2_multiplicity_subsampling_sessionInfo.txt
N_ITER = 1000; SEED = 42; KEEP_FRAC = 0.80 (drop 20%)
Family size m = 4; α = 0.05; Bonferroni α_adj = 0.0125

## Inputs
Loaded: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/primary_model_v2.rds
Analysis data: 8938 hauls, 158 rectangles, years 1985–2015
Part A H2 source: `wb_car_v2` FP_between slopes from /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/phase_v2_fp_slopes_by_phase.csv
Part A H3 source: `wb_car_v2` FP_within slopes — own independent m = 4 Bonferroni family (spatial vs temporal pathways kept separate; not pooled with H2).
Part B statistic: OLS `abs_residual ~ FP_*` × phase IQR → pct gap change (same transform as proportional-effects tables).

## Part A — Bonferroni correction (separate H2 and H3 families)
Each family = four phase-specific slopes (m = 4). H2 and H3 are corrected separately because they test distinct, independently motivated disturbance pathways (spatial fishing pressure vs temporal fishing pressure). Existing spatial-null / permutation / KNN checks are unaffected.
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2_multiplicity_correction_by_phase.csv

### H2 (`FP_between`)
| phase | gap change | raw p | Bonferroni p | sig α=0.05 | sig α_adj=0.0125 |
|---|---|---|---|---|---|
| 1985-1991 | widened 0.3% | 0.9468 | 1.0000 | N | N |
| 1992-2001 | closed 7.2% | 0.0501 | 0.2003 | N | N |
| 2002-2007 | closed 0.6% | 0.8902 | 1.0000 | N | N |
| 2008-2015 | widened 13.0% | 0.0020 | 0.0081 | Y | Y |
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2_multiplicity_correction_summary.md

Family of four phase-specific H2 (`FP_between`) contrasts from `wb_car_v2` (α = 0.05; Bonferroni α_adj = 0.0125). Uncorrected significant phases: 2008-2015. After Bonferroni: 2008-2015. H3 is corrected separately (see `h3_multiplicity_correction_summary.md`); H2 and H3 are not pooled into a joint m = 8 family.
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h3_multiplicity_correction_by_phase.csv

### H3 (`FP_within`)
| phase | gap change | raw p | Bonferroni p | sig α=0.05 | sig α_adj=0.0125 |
|---|---|---|---|---|---|
| 1985-1991 | widened 5.4% | 0.0009 | 0.0037 | Y | Y |
| 1992-2001 | closed 2.2% | 0.0127 | 0.0508 | Y | N |
| 2002-2007 | widened 4.0% | 0.0131 | 0.0523 | Y | N |
| 2008-2015 | closed 4.0% | 0.0028 | 0.0112 | Y | Y |
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h3_multiplicity_correction_summary.md

Family of four phase-specific H3 (`FP_within`) contrasts from `wb_car_v2` (α = 0.05; Bonferroni α_adj = 0.0125). Uncorrected significant phases: 1985-1991, 1992-2001, 2002-2007, 2008-2015. After Bonferroni: 1985-1991, 2008-2015. H2 is corrected separately (see `h2_multiplicity_correction_summary.md`); H2 and H3 are FWER-corrected as separate families because they test distinct, independently motivated disturbance pathways (spatial vs temporal fishing pressure), not because of any data-driven reason to keep them apart.

## Part B — Rectangle residual sub-sampling (H2 and H3)
Unit of resampling: rectangles present in each phase. Each iteration keeps 80% without replacement (uniform; no stratification), then recomputes the IQR contrast via OLS on haul-level EEoS residuals from those rectangles. Full-sample point estimates / significance calls come from the presented model slopes (H2: `wb_car_v2`; H3: `wb_car_v2`) and proportional-effects IQR gap-change. Subsample p-values are OLS (derived-statistic check, not a mixed-model refit).

### Full-sample reference (headline IQR gap-change)
  H2 1985-1991: contrast=-0.28% (widened) p=0.9468 sig=N
  H2 1992-2001: contrast=+7.18% (closed) p=0.0501 sig=N
  H2 2002-2007: contrast=+0.55% (closed) p=0.8902 sig=N
  H2 2008-2015: contrast=-13.01% (widened) p=0.0020 sig=Y
  H3 1985-1991: contrast=-5.43% (widened) p=0.0009 sig=Y
  H3 1992-2001: contrast=+2.24% (closed) p=0.0127 sig=Y
  H3 2002-2007: contrast=-3.99% (widened) p=0.0131 sig=Y
  H3 2008-2015: contrast=+3.98% (closed) p=0.0028 sig=Y
  phase 1985-1991: 156 rectangles available for sampling
  phase 1992-2001: 156 rectangles available for sampling
  phase 2002-2007: 158 rectangles available for sampling
  phase 2008-2015: 157 rectangles available for sampling
  iteration 1 / 1000 ...
  iteration 100 / 1000 ...
  iteration 200 / 1000 ...
  iteration 300 / 1000 ...
  iteration 400 / 1000 ...
  iteration 500 / 1000 ...
  iteration 600 / 1000 ...
  iteration 700 / 1000 ...
  iteration 800 / 1000 ...
  iteration 900 / 1000 ...
  iteration 1000 / 1000 ...
Completed 8000 iteration×phase×hypothesis rows (0 not-ok); runtime 9.4 sec.
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_residual_subsampling_iterations.csv
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_residual_subsampling_summary_H2.csv
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_residual_subsampling_summary_H3.csv

### H2 summary
| phase | full contrast | subsample median [2.5, 97.5] | % sign match | % sign+sig match | n_ok |
|---|---|---|---|---|---|
| 1985-1991 | -0.28% | +5.92% [+1.79, +10.21] | 0.5% | 0.5% | 1000 |
| 1992-2001 | +7.18% | +10.21% [+6.58, +14.07] | 100.0% | 0.0% | 1000 |
| 2002-2007 | +0.55% | +5.56% [+1.76, +9.01] | 99.7% | 21.8% | 1000 |
| 2008-2015 | -13.01% | -5.81% [-9.34, -2.78] | 100.0% | 84.6% | 1000 |

### H3 summary
| phase | full contrast | subsample median [2.5, 97.5] | % sign match | % sign+sig match | n_ok |
|---|---|---|---|---|---|
| 1985-1991 | -5.43% | -7.31% [-9.90, -4.42] | 100.0% | 99.8% | 1000 |
| 1992-2001 | +2.24% | -1.13% [-2.58, +0.12] | 3.7% | 0.0% | 1000 |
| 2002-2007 | -3.99% | -0.71% [-2.52, +1.20] | 76.6% | 0.4% | 1000 |
| 2008-2015 | +3.98% | +3.58% [+1.78, +5.33] | 100.0% | 75.4% | 1000 |
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/figures/h2_residual_subsampling_contrast_histograms.png
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/figures/h3_residual_subsampling_contrast_histograms.png
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_residual_subsampling_summary.md
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_residual_subsampling_objects.rds
