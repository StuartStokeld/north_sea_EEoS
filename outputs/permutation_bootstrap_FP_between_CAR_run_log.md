# FP_between spatial confounding bootstrap (CAR) — run log

Rectangle-level permutation of FP_between under the primary CAR within-between model. Destroys the spatial arrangement of the H2 covariate while leaving residual, FP_within, phase_v2, rectangle IDs, and the queen-contiguity adjacency matrix untouched.

## Session
sessionInfo written to: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/permutation_bootstrap_FP_between_CAR_sessionInfo.txt
spaMM 4.6.65
N_BOOT = 1000; SEED = 42; N_CORES = 1

## Inputs
Adjacency: loaded from h2h3_car_adjacency.rds$adjMatrix; confirmed identical to phase_v2_reporting_model_objects.rds$adjMatrix
adjMatrix dim = 158 x 158; class = matrix/array
Loaded data from: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/primary_model_v2.rds
Phase scheme: phase_v2 (column `phase_v2`)
Phase levels: 1985-1991 | 1992-2001 | 2002-2007 | 2008-2015
Analysis data: 8938 hauls, 158 rectangles, years 1985–2015
Formula: abs_residual ~ FP_between * phase_v2 + FP_within * phase_v2 +      adjacency(1 | stat_rec)
FP_between unique per rectangle: 158 values; range [5.974, 10.687]
Observed CAR source: primary_model_v2.rds$fit_wb_car_v2
Permutation sanity check passed: only FP_between changes; FP_within / residual / stat_rec / phase_v2 / adjMatrix untouched.

## Step 1 — Observed H2 coefficients (CAR baseline)
Observed fixef FP_between (reference phase 1985-1991): +0.000804
  SE = 0.012057; 95% CI [-0.022828, 0.024436]; z = 0.067; p = 0.9468
  Phase 1985-1991 slope = +0.000804 (SE 0.012057; 95% CI [-0.022828, 0.024436]; p = 0.9468)
  Phase 1992-2001 slope = -0.022576 (SE 0.011523; 95% CI [-0.045160, 0.000008]; p = 0.05008)
  Phase 2002-2007 slope = -0.001649 (SE 0.011944; 95% CI [-0.025059, 0.021761]; p = 0.8902)
  Phase 2008-2015 slope = +0.035887 (SE 0.011622; 95% CI [0.013109, 0.058666]; p = 0.002015)

## Steps 2–3 — Rectangle-level FP_between permutation + CAR refit
Each replicate: sample(FP_between) across the 158 rectangles once, reassign to all hauls in that rectangle, refit CAR with spaMM::fitme(..., method = REML).

### Matched permutation procedure (explicit)
For each replicate: (1) one global shuffle of the rectangle-level FP_between values; (2) one refit of the full CAR formula with fixed adjMatrix; (3) one fixef() extract from that single fit, recording the reference-phase FP_between main effect and the FP_between × phase_v2 interaction increments (combined to phase slopes as main + interaction). Not four independent shuffle-and-refit procedures. The resulting null distributions are columns of one n_boot × K matrix — matched randomizations.
Running sequentially (replicate)
Finished: n_boot = 1000; n_failed = 0; n_ok = 1000; runtime = 150.5 sec (0.15 sec/rep)
All iterations produced finite FP_between coefficients.
Runtime practicality: 2.5 min for 1000 CAR refits (0.15 sec/rep) — 1000 iterations is practical at this wall-clock cost.

## Step 4 — Observed vs permutation null (CAR)
FP_between (reference-phase main effect, 1985-1991): obs=+0.000804; null mean=-0.000367 sd=0.009386 iqr=0.013039; 95% null [-0.016685, 0.018681]; p_emp=0.9351; inside_95=TRUE
  Direction: permutation null closer to zero than observed (spatial arrangement strengthens |coef|)
  Interpretation: H2 effect does not depend on the spatial arrangement of FP_between. No evidence the CAR spatial intercept and FP_between are substituting for one another. Reported effect is not an artifact of spatial confounding.
Phase 1985-1991 FP_between slope: obs=+0.000804; null mean=-0.000367 sd=0.009386 iqr=0.013039; 95% null [-0.016685, 0.018681]; p_emp=0.9351; inside_95=TRUE
  Direction: permutation null closer to zero than observed (spatial arrangement strengthens |coef|)
  Interpretation: H2 effect does not depend on the spatial arrangement of FP_between. No evidence the CAR spatial intercept and FP_between are substituting for one another. Reported effect is not an artifact of spatial confounding.
Phase 1992-2001 FP_between slope: obs=-0.022576; null mean=-0.000403 sd=0.008483 iqr=0.011817; 95% null [-0.016469, 0.016130]; p_emp=0.01299; inside_95=FALSE
  Direction: permutation null closer to zero than observed (spatial arrangement strengthens |coef|)
  Interpretation: The CAR spatial intercept and FP_between are competing for the same spatial signal when FP_between's real spatial arrangement is present. The reported H2 effect is at least partly attributable to this overlap, not purely to the fishing-pressure effect itself.
Phase 2002-2007 FP_between slope: obs=-0.001649; null mean=-0.000510 sd=0.008070 iqr=0.010740; 95% null [-0.016295, 0.014998]; p_emp=0.8332; inside_95=TRUE
  Direction: permutation null closer to zero than observed (spatial arrangement strengthens |coef|)
  Interpretation: H2 effect does not depend on the spatial arrangement of FP_between. No evidence the CAR spatial intercept and FP_between are substituting for one another. Reported effect is not an artifact of spatial confounding.
Phase 2008-2015 FP_between slope: obs=+0.035887; null mean=-0.000028 sd=0.008943 iqr=0.012037; 95% null [-0.018104, 0.018573]; p_emp=0.000999 (< 0.001); inside_95=FALSE
  Direction: permutation null closer to zero than observed (spatial arrangement strengthens |coef|)
  Interpretation: The CAR spatial intercept and FP_between are competing for the same spatial signal when FP_between's real spatial arrangement is present. The reported H2 effect is at least partly attributable to this overlap, not purely to the fishing-pressure effect itself.

## Deliverables
Wrote: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/permutation_bootstrap_FP_between_CAR_results.csv
Results CSV retains all 1000 iterations (converged + failed); failed not dropped.
Wrote: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/figures/permutation_bootstrap_FP_between_CAR_null.png
Wrote: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/permutation_bootstrap_FP_between_CAR_summary.md
Wrote: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/permutation_bootstrap_FP_between_CAR_objects.rds

## Headline
**Headline (phase-specific H2 slopes, phase_v2, CAR):** at least one presented phase-specific `FP_between` slope falls outside its spatial-permutation null 95% interval under the CAR model, indicating that the reported H2 effect depends on the real spatial arrangement of fishing pressure and is at least partly entangled with the CAR spatial term's signal.
