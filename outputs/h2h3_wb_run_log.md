# H2/H3 within-between fishing-pressure decomposition — run log

Separates between-rectangle (H2) and within-rectangle (H3) fishing-pressure variation. Biomass excluded. Same panel / phase / (1|stat_rec) as the biomass-free primary results run. No ecological interpretation beyond labelling which coefficients answer which hypothesis.

## Session
sessionInfo written to: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_wb_sessionInfo.txt
glmmTMB 1.1.14; spaMM available = TRUE (4.6.65)

## Data and FP within-between transformation
CAR adjacency built from the panel (158 rectangles, 0 isolated) and saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_car_adjacency.rds
Analysis data: 8665 hauls, 158 rectangles, years 1985–2015 (rebuilt via build_feasibility_data() from current haul_eeos_predictions.rds; rectangles match CAR adjacency).
FP_between: time-invariant rectangle mean of log(hours+1); var = 1.2645; range = [5.974, 10.816].
FP_within: haul-level deviation from rectangle mean; var = 0.6795; range = [-5.205, 2.798].

### Sanity check: FP_between vs FP_within correlation
Correlation(FP_between, FP_within) = -1.48932e-15 (expected ≈ 0 by construction).
Max |within-rectangle mean of FP_within| = 1.197e-15; mean abs = 4.839e-16 (expected ≈ 0).
Sanity check passed: between and within components are effectively uncorrelated.

## Primary model fit
Formula: abs_residual ~ FP_between * phase + FP_within * phase + (1 | stat_rec) [REML]
H2 answered by FP_between (+ phase interactions / phase-specific between slopes). H3 answered by FP_within (+ phase interactions / phase-specific within slopes).
Primary within-between fit time: 0.27 sec.

## Sensitivity: CAR with decomposed terms
Fitting CAR: abs_residual ~ FP_between * phase + FP_within * phase + adjacency(1 | stat_rec)
CAR within-between fit time: 0.31 sec.
Saved CAR FE table: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_wb_car_fixed_effects.csv

## Deferred sensitivity
GAM / continuous-year version of the within-between decomposition is DEFERRED (timeline). Not silently dropped — flag here for a follow-up if needed.
Saved model objects: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_wb_model_objects.rds

## 1. Primary fixed-effects table (H2/H3 labelled)
Fixed effects:
  - (Intercept)                         est=+0.7482 SE=0.1158 z=+6.46 p=1.029e-10  [control]
  - FP_between                          est=-0.0153 SE=0.0127 z=-1.21 p=2.265e-01  [H2_spatial_between]
  - phase1989-2000                      est=+0.2153 SE=0.0915 z=+2.35 p=1.865e-02  [control]
  - phase2001-2007                      est=+0.2580 SE=0.0946 z=+2.73 p=6.372e-03  [control]
  - phase2008-2015                      est=-0.1914 SE=0.0946 z=-2.02 p=4.296e-02  [control]
  - FP_within                           est=+0.0157 SE=0.0116 z=+1.35 p=1.765e-01  [H3_temporal_within]
  - FP_between:phase1989-2000           est=-0.0166 SE=0.0098 z=-1.69 p=9.033e-02  [H2_spatial_between]
  - FP_between:phase2001-2007           est=-0.0202 SE=0.0102 z=-1.98 p=4.750e-02  [H2_spatial_between]
  - FP_between:phase2008-2015           est=+0.0218 SE=0.0101 z=+2.15 p=3.178e-02  [H2_spatial_between]
  - phase1989-2000:FP_within            est=-0.0336 SE=0.0148 z=-2.27 p=2.309e-02  [H3_temporal_within]
  - phase2001-2007:FP_within            est=+0.0213 SE=0.0158 z=+1.35 p=1.780e-01  [H3_temporal_within]
  - phase2008-2015:FP_within            est=-0.0476 SE=0.0147 z=-3.25 p=1.160e-03  [H3_temporal_within]
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_wb_primary_fixed_effects.csv

Phase-specific slopes (primary):
  - [H2_spatial_between] FP_between / 1985-1988: slope=-0.0153 SE=0.0127 CI=[-0.0402, +0.0095] p=2.265e-01
  - [H2_spatial_between] FP_between / 1989-2000: slope=-0.0319 SE=0.0102 CI=[-0.0519, -0.0120] p=1.689e-03
  - [H2_spatial_between] FP_between / 2001-2007: slope=-0.0356 SE=0.0105 CI=[-0.0561, -0.0150] p=6.868e-04
  - [H2_spatial_between] FP_between / 2008-2015: slope=+0.0064 SE=0.0104 CI=[-0.0139, +0.0268] p=5.356e-01
  - [H3_temporal_within] FP_within / 1985-1988: slope=+0.0157 SE=0.0116 CI=[-0.0071, +0.0386] p=1.765e-01
  - [H3_temporal_within] FP_within / 1989-2000: slope=-0.0178 SE=0.0098 CI=[-0.0370, +0.0013] p=6.776e-02
  - [H3_temporal_within] FP_within / 2001-2007: slope=+0.0370 SE=0.0099 CI=[+0.0177, +0.0563] p=1.781e-04
  - [H3_temporal_within] FP_within / 2008-2015: slope=-0.0319 SE=0.0079 CI=[-0.0474, -0.0164] p=5.352e-05
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_wb_fp_slopes_by_phase.csv

## 2. Joint Wald tests
  - H2_all_between_phase_slopes_joint_zero: chi2(4)=47.426, p=1.243e-09
  - H3_all_within_phase_slopes_joint_zero: chi2(4)=37.014, p=1.789e-07
  - H3_within_phase_interactions_joint_zero: chi2(3)=35.998, p=7.494e-08
  - H2_between_phase_interactions_joint_zero: chi2(3)=42.961, p=2.508e-09
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_wb_wald_tests.csv

## 3. Comparison to blended log_hours_total model
Blended model fitted; slopes saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_wb_blended_slopes_by_phase.csv
Per-phase blended vs decomposed slopes:
  - 1985-1988: blended=+0.0000 | between(H2)=-0.0153 (p=2.265e-01) | within(H3)=+0.0157 (p=1.765e-01)
  - 1989-2000: blended=-0.0187 | between(H2)=-0.0319 (p=1.689e-03) | within(H3)=-0.0178 (p=6.776e-02)
  - 2001-2007: blended=-0.0060 | between(H2)=-0.0356 (p=6.868e-04) | within(H3)=+0.0370 (p=1.781e-04)
  - 2008-2015: blended=+0.0020 | between(H2)=+0.0064 (p=5.356e-01) | within(H3)=-0.0319 (p=5.352e-05)
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_wb_blended_comparison.csv

## 5. Diagnostics (primary within-between model)
Convergence: code=0, Hessian PD=TRUE, max|grad|=1.744e-04, any NA SE=FALSE
Nakagawa R2: marginal=0.0156, conditional=0.2221; rect SD=0.1329; resid SD=0.2580
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_wb_model_fit.csv
Partial pooling: Spearman cor(log n_hauls, shrinkage_ratio)=-0.336 across 158 rectangles.
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_wb_partial_pooling.csv
Saved figure: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/figures/h2h3_wb_partial_pooling.png
Saved figure: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/figures/h2h3_wb_fp_slopes_by_phase.png

## Coefficient → hypothesis mapping (no further interpretation)
H2 (spatial / persistent pressure): FP_between main effect, FP_between × phase interactions, and the four phase-specific FP_between slopes.
H3 (temporal / own-rectangle deviation): FP_within main effect, FP_within × phase interactions, and the four phase-specific FP_within slopes. The joint test of FP_within × phase interactions is the direct parallel to the previous blended interaction test for change across phases.

## Outputs
- /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_wb_primary_fixed_effects.csv
- /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_wb_fp_slopes_by_phase.csv
- /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_wb_wald_tests.csv
- /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_wb_blended_comparison.csv
- /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_wb_partial_pooling.csv
- /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_wb_model_fit.csv
- /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_wb_model_objects.rds
- /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_wb_car_fixed_effects.csv
- /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/figures/h2h3_wb_partial_pooling.png
- /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/figures/h2h3_wb_fp_slopes_by_phase.png
- /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_wb_sessionInfo.txt
- /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_wb_run_log.md (this file)
