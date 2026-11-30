# Spec A on CAR — Task 1 identifiability diagnostic

sessionInfo: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/spec_a_car_identifiability_sessionInfo.txt
spaMM 4.6.65

## Inputs
Primary CAR: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/primary_model_v2.rds
adjMatrix: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_car_adjacency.rds
FP_between_lag: recomputed from current FP_between with /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/knn_listw_k4.rds; saved /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/fp_between_lag_rectangle.rds
n hauls = 8938; n rectangles = 158
Primary CAR rho = 0.131030 (admissible [-0.263426, 0.131705]); lambda = 0.0092457; phi = 0.064003

## Fit CAR + FP_between_lag
Formula: abs_residual ~ FP_between * phase_v2 + FP_between_lag * phase_v2 +      FP_within * phase_v2 + adjacency(1 | stat_rec)
Fit elapsed: 0.30 sec
Warnings: none
CAR+lag rho = 0.130980 (admissible [-0.263426, 0.131705]); lambda = 0.00942139; phi = 0.0637977
Δ rho (lag − primary) = -0.000050; frac of upper bound: primary=0.9983, lag=0.9982

## Phase coefficients and SEs
  FP_between 1985-1991: est=+0.010759 SE=0.015506
  FP_between 1992-2001: est=-0.001206 SE=0.014700
  FP_between 2002-2007: est=+0.002060 SE=0.015549
  FP_between 2008-2015: est=+0.003181 SE=0.015061
  FP_between_lag 1985-1991: est=-0.020070 SE=0.022985; SE/FP_between=1.48; SE/RE_lag=NA
  FP_between_lag 1992-2001: est=-0.036486 SE=0.022106; SE/FP_between=1.50; SE/RE_lag=NA
  FP_between_lag 2002-2007: est=-0.010108 SE=0.022838; SE/FP_between=1.47; SE/RE_lag=NA
  FP_between_lag 2008-2015: est=+0.044545 SE=0.021997; SE/FP_between=1.46; SE/RE_lag=NA

## cor(FP_between_lag, CAR spatial BLUPs)
cor(FP_between_lag, primary-CAR BLUPs) = -0.1790
cor(FP_between_lag, CAR+lag BLUPs) = -0.1541

## Gate decision
Flag rho shift: FALSE (Δrho=-0.000050)
Flag |cor(lag, BLUP)| > 0.7: FALSE (primary=-0.1790, lagfit=-0.1541)
Flag SE inflation: FALSE (max SE_lag/SE_FP=1.50; max SE_lag/SE_RE=NA)
Flag convergence warnings: FALSE
Both fits near CAR rho upper bound: TRUE

**GATE: CLEAR**
Task 1 clears: proceed to Task 2 (CAR+lag permutation bootstrap).
