# H2/H3 within-between fishing-pressure decomposition — run log

Separates between-rectangle (H2) and within-rectangle (H3) fishing-pressure variation. Biomass excluded. Same panel / phase / (1|stat_rec) as the biomass-free primary results run. No ecological interpretation beyond labelling which coefficients answer which hypothesis.

## Session
sessionInfo written to: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_wb_sessionInfo.txt
glmmTMB 1.1.14; spaMM available = TRUE (4.6.65)

## Data and FP within-between transformation
CAR adjacency built from the panel (158 rectangles, 0 isolated) and saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_car_adjacency.rds
Analysis data: 8938 hauls, 158 rectangles, years 1985–2015 (rebuilt via build_feasibility_data() from current haul_eeos_predictions.rds; rectangles match CAR adjacency).
FP_between: time-invariant rectangle mean of log(hours+1); var = 1.2318; range = [5.974, 10.687].
FP_within: haul-level deviation from rectangle mean; var = 0.6861; range = [-5.216, 2.792].

### Sanity check: FP_between vs FP_within correlation
Correlation(FP_between, FP_within) = 7.66126e-16 (expected ≈ 0 by construction).
Max |within-rectangle mean of FP_within| = 1.197e-15; mean abs = 4.786e-16 (expected ≈ 0).
Sanity check passed: between and within components are effectively uncorrelated.

## Primary model fit
Formula: abs_residual ~ FP_between * phase + FP_within * phase + (1 | stat_rec) [REML]
H2 answered by FP_between (+ phase interactions / phase-specific between slopes). H3 answered by FP_within (+ phase interactions / phase-specific within slopes).
Primary within-between fit time: 0.30 sec.

## Sensitivity: CAR with decomposed terms
Fitting CAR: abs_residual ~ FP_between * phase + FP_within * phase + adjacency(1 | stat_rec)
CAR within-between fit time: 0.33 sec.
Saved CAR FE table: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_wb_car_fixed_effects.csv

## Deferred sensitivity
GAM / continuous-year version of the within-between decomposition is DEFERRED (timeline). Not silently dropped — flag here for a follow-up if needed.
Saved model objects: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_wb_model_objects.rds

## 1. Primary fixed-effects table (H2/H3 labelled)
Fixed effects:
  - (Intercept)                         est=+0.8342 SE=0.1107 z=+7.54 p=4.835e-14  [control]
  - FP_between                          est=-0.0163 SE=0.0122 z=-1.34 p=1.805e-01  [H2_spatial_between]
  - phase1989-2000                      est=+0.2573 SE=0.0839 z=+3.07 p=2.175e-03  [control]
  - phase2001-2007                      est=+0.1545 SE=0.0872 z=+1.77 p=7.652e-02  [control]
  - phase2008-2015                      est=-0.2821 SE=0.0872 z=-3.23 p=1.221e-03  [control]
  - FP_within                           est=+0.0281 SE=0.0106 z=+2.65 p=8.037e-03  [H3_temporal_within]
  - FP_between:phase1989-2000           est=-0.0190 SE=0.0090 z=-2.12 p=3.428e-02  [H2_spatial_between]
  - FP_between:phase2001-2007           est=-0.0065 SE=0.0094 z=-0.69 p=4.930e-01  [H2_spatial_between]
  - FP_between:phase2008-2015           est=+0.0351 SE=0.0094 z=+3.75 p=1.777e-04  [H2_spatial_between]
  - phase1989-2000:FP_within            est=-0.0368 SE=0.0139 z=-2.64 p=8.254e-03  [H3_temporal_within]
  - phase2001-2007:FP_within            est=+0.0098 SE=0.0148 z=+0.66 p=5.083e-01  [H3_temporal_within]
  - phase2008-2015:FP_within            est=-0.0511 SE=0.0137 z=-3.74 p=1.861e-04  [H3_temporal_within]
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_wb_primary_fixed_effects.csv

Phase-specific slopes (primary):
  - [H2_spatial_between] FP_between / 1985-1988: slope=-0.0163 SE=0.0122 CI=[-0.0401, +0.0075] p=1.805e-01
  - [H2_spatial_between] FP_between / 1989-2000: slope=-0.0353 SE=0.0102 CI=[-0.0553, -0.0152] p=5.606e-04
  - [H2_spatial_between] FP_between / 2001-2007: slope=-0.0227 SE=0.0106 CI=[-0.0435, -0.0020] p=3.136e-02
  - [H2_spatial_between] FP_between / 2008-2015: slope=+0.0188 SE=0.0105 CI=[-0.0017, +0.0394] p=7.277e-02
  - [H3_temporal_within] FP_within / 1985-1988: slope=+0.0281 SE=0.0106 CI=[+0.0073, +0.0488] p=8.037e-03
  - [H3_temporal_within] FP_within / 1989-2000: slope=-0.0088 SE=0.0096 CI=[-0.0276, +0.0101] p=3.620e-01
  - [H3_temporal_within] FP_within / 2001-2007: slope=+0.0379 SE=0.0096 CI=[+0.0191, +0.0566] p=7.568e-05
  - [H3_temporal_within] FP_within / 2008-2015: slope=-0.0231 SE=0.0076 CI=[-0.0380, -0.0081] p=2.459e-03
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_wb_fp_slopes_by_phase.csv

## 2. Joint Wald tests
  - H2_all_between_phase_slopes_joint_zero: chi2(4)=69.444, p=2.974e-14
  - H3_all_within_phase_slopes_joint_zero: chi2(4)=34.204, p=6.766e-07
  - H3_within_phase_interactions_joint_zero: chi2(3)=33.416, p=2.632e-07
  - H2_between_phase_interactions_joint_zero: chi2(3)=67.168, p=1.724e-14
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_wb_wald_tests.csv

## 3. Comparison to blended log_hours_total model
Blended model fitted; slopes saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_wb_blended_slopes_by_phase.csv
Per-phase blended vs decomposed slopes:
  - 1985-1988: blended=+0.0042 | between(H2)=-0.0163 (p=1.805e-01) | within(H3)=+0.0281 (p=8.037e-03)
  - 1989-2000: blended=-0.0167 | between(H2)=-0.0353 (p=5.606e-04) | within(H3)=-0.0088 (p=3.620e-01)
  - 2001-2007: blended=+0.0078 | between(H2)=-0.0227 (p=3.136e-02) | within(H3)=+0.0379 (p=7.568e-05)
  - 2008-2015: blended=+0.0159 | between(H2)=+0.0188 (p=7.277e-02) | within(H3)=-0.0231 (p=2.459e-03)
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_wb_blended_comparison.csv

## 5. Diagnostics (primary within-between model)
Convergence: code=0, Hessian PD=TRUE, max|grad|=2.807e-05, any NA SE=FALSE
Nakagawa R2: marginal=0.0210, conditional=0.2319; rect SD=0.1329; resid SD=0.2536
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_wb_model_fit.csv
Partial pooling: Spearman cor(log n_hauls, shrinkage_ratio)=-0.277 across 158 rectangles.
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
