# FP_between spatial confounding bootstrap — CAR Spec A — run log

Task 2: permute FP_between, recompute FP_between_lag from KNN(k=4), refit CAR+lag. Gate CLEAR required from Task 1.
sessionInfo: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/permutation_bootstrap_FP_between_CAR_spec_a_sessionInfo.txt
spaMM 4.6.65; N_BOOT=1000; SEED=42; N_CORES=4

## Inputs
CAR+lag fit: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/primary_model_v2_spec_a_car.rds
k-NN: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/knn_listw_k4.rds
Formula: abs_residual ~ FP_between * phase_v2 + FP_between_lag * phase_v2 +      FP_within * phase_v2 + adjacency(1 | stat_rec)
n=8938 hauls; 158 rectangles

## Lag recomputation spot-check
max |helper lag − manual lag| after one shuffle = 0
Spot-check passed: lag recomputed from permuted FP_between; FP_within unchanged.

## Observed coefficients (CAR+lag)
  1985-1991 FP_between slope = +0.010759
  1992-2001 FP_between slope = -0.001206
  2002-2007 FP_between slope = +0.002060
  2008-2015 FP_between slope = +0.003181

## Runtime probe (5 replicates)
Probe: 1.17 sec / 5 = 0.23 sec/rep; projected full run ≈ 58.5 sec (1.0 min) at N_CORES=4

## Permutation loop
Running parallel::mclapply, mc.cores = 4
Finished: n_boot=1000; n_failed=0; n_ok=1000; runtime=41.0 sec (0.04 sec/rep wall)

## Observed vs null (CAR+lag)
FP_between (ref 1985-1991): obs=+0.010759; null 95% [-0.019806, 0.020369]; p=0.3067; inside=TRUE
Phase 1985_1991 FP_between slope: obs=+0.010759; null 95% [-0.019806, 0.020369]; p=0.3067; inside=TRUE
Phase 1992_2001 FP_between slope: obs=-0.001206; null 95% [-0.018149, 0.018563]; p=0.8991; inside=TRUE
Phase 2002_2007 FP_between slope: obs=+0.002060; null 95% [-0.017679, 0.017210]; p=0.8182; inside=TRUE
Phase 2008_2015 FP_between slope: obs=+0.003181; null 95% [-0.019546, 0.019108]; p=0.7463; inside=TRUE
CAR-alone slopes read from permutation_bootstrap_FP_between_CAR_summary.md

## Comparison vs CAR-alone confounded phases
| Phase | CAR-alone confounded? | CAR+lag confounded? | CAR+lag obs |
|---|---|---|---|
| 1985-1991 | No | No | +0.0108 |
| 1992-2001 | Yes | No | -0.0012 |
| 2002-2007 | No | No | +0.0021 |
| 2008-2015 | Yes | No | +0.0032 |

**Headline (CAR Spec A):** lag term clears all CAR-alone confounded phases (1992-2001, 2008-2015).
