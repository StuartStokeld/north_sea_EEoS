# H2 CAR rectangle sub-sampling — run log

Refit `adjacency(1|stat_rec)` CAR on global rectangle subsamples (retention 80/60/40%; 1000 iterations each). Paired seeds with RE companion. Deliverable = H2 and H3 from the shared CAR fit.

## Session
sessionInfo written to: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_car_subsampling_sessionInfo.txt
spaMM 4.6.65
N_ITER = 1000; SEED = 42; retention = 80%, 60%, 40%
IQR convention: fixed full-sample IQR(FP_between) + fixed phase baselines (matches phase_v2 reporting and RE Part B).

## Inputs
Loaded: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/primary_model_v2.rds
adjMatrix: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_car_adjacency.rds (158 x 158)
Full sample: 8938 hauls, 158 rectangles; IQR(FP_between)=1.8106 (fixed)
Formula: abs_residual ~ FP_between * phase_v2 + FP_within * phase_v2 +      adjacency(1 | stat_rec)
H2 reference: wb_car_v2 from phase_v2_proportional_effects_H2.csv
  H2 1985-1991: contrast=-0.28% (widened) slope=+0.0008 p=0.9468 sig=N
  H2 1992-2001: contrast=+7.18% (closed) slope=-0.0226 p=0.0501 sig=N
  H2 2002-2007: contrast=+0.55% (closed) slope=-0.0016 p=0.8902 sig=N
  H2 2008-2015: contrast=-13.01% (widened) slope=+0.0359 p=0.0020 sig=Y
H3 reference: wb_car_v2 from phase_v2_proportional_effects_H3.csv
  H3 1985-1991: contrast=-5.43% (widened) slope=+0.0287 p=0.0009 sig=Y
  H3 1992-2001: contrast=+2.24% (closed) slope=-0.0267 p=0.0127 sig=Y
  H3 2002-2007: contrast=-3.99% (widened) slope=+0.0262 p=0.0131 sig=Y
  H3 2008-2015: contrast=+3.98% (closed) slope=-0.0227 p=0.0028 sig=Y

## Benchmark
Single-fit 80%: 0.282 sec (isolates=0); 40%: 0.171 sec (isolates=2)
Projected 3000 fits ≈ 14.1 min sequential (using 80% time)

## Batch
### Retention 80% (1000 iterations)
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
### Retention 60% (1000 iterations)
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
### Retention 40% (1000 iterations)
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
Batch runtime: 275.8 sec (4.60 min; 0.09 sec/fit average)
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_car_subsampling_iterations.csv
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_car_subsampling_convergence_by_retention.csv

### Convergence by retention (isolates logged, not auto-excluded)
  80%: attempted=1000; converged=1000 (100.0%); excluded=0; singular/boundary warns=0; iters with isolates=34 (max isolates=1); min thinnest-phase n_rect=124; min degree=0
  60%: attempted=1000; converged=1000 (100.0%); excluded=0; singular/boundary warns=0; iters with isolates=421 (max isolates=4); min thinnest-phase n_rect=93; min degree=0
  40%: attempted=1000; converged=1000 (100.0%); excluded=0; singular/boundary warns=0; iters with isolates=940 (max isolates=9); min thinnest-phase n_rect=61; min degree=0
Minimum realized thinnest-phase rectangle count at 40% retention: 61
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_car_subsampling_summary_H2.csv

### H2 summary
| Phase | Retention | Full-sample GLMM contrast | Subsample median [2.5, 97.5] | % sign match | % same sign and same significance status as the full sample | % same sign and p < 0.05 | % converged |
|---|---|---|---|---|---|---|---|
| 1985-1991 | 80% | -0.28% | +1.92% [-4.24, +7.55] | 24.1% | 24.1% | 0.0% | 100.0% |
| 1985-1991 | 60% | -0.28% | +2.87% [-5.01, +10.87] | 23.9% | 23.7% | 0.2% | 100.0% |
| 1985-1991 | 40% | -0.28% | +4.08% [-7.92, +14.85] | 25.4% | 25.2% | 0.2% | 100.0% |
| 1992-2001 | 80% | +7.18% | +9.23% [+4.15, +14.49] | 100.0% | 29.8% | 70.2% | 100.0% |
| 1992-2001 | 60% | +7.18% | +10.08% [+3.27, +16.99] | 99.8% | 35.5% | 64.3% | 100.0% |
| 1992-2001 | 40% | +7.18% | +11.11% [+0.87, +19.81] | 98.2% | 44.6% | 53.6% | 100.0% |
| 2002-2007 | 80% | +0.55% | +2.84% [-2.71, +8.36] | 84.7% | 82.1% | 2.6% | 100.0% |
| 2002-2007 | 60% | +0.55% | +3.53% [-3.65, +11.37] | 83.9% | 77.6% | 6.3% | 100.0% |
| 2002-2007 | 40% | +0.55% | +4.58% [-6.43, +13.62] | 81.2% | 71.8% | 9.4% | 100.0% |
| 2008-2015 | 80% | -13.01% | -10.41% [-16.28, -4.97] | 100.0% | 70.5% | 70.5% | 100.0% |
| 2008-2015 | 60% | -13.01% | -9.42% [-17.65, -1.94] | 99.6% | 40.5% | 40.5% | 100.0% |
| 2008-2015 | 40% | -13.01% | -8.46% [-19.94, +1.11] | 95.6% | 23.4% | 23.4% | 100.0% |
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_car_subsampling_summary_H3.csv

### H3 summary
| Phase | Retention | Full-sample GLMM contrast | Subsample median [2.5, 97.5] | % sign match | % same sign and same significance status as the full sample | % same sign and p < 0.05 | % converged |
|---|---|---|---|---|---|---|---|
| 1985-1991 | 80% | -5.43% | -5.60% [-8.07, -2.92] | 100.0% | 92.9% | 92.9% | 100.0% |
| 1985-1991 | 60% | -5.43% | -5.64% [-9.60, -1.07] | 99.1% | 74.0% | 74.0% | 100.0% |
| 1985-1991 | 40% | -5.43% | -5.55% [-12.12, +0.50] | 96.3% | 55.4% | 55.4% | 100.0% |
| 1992-2001 | 80% | +2.24% | +2.24% [+1.17, +3.24] | 99.9% | 69.5% | 69.5% | 100.0% |
| 1992-2001 | 60% | +2.24% | +2.22% [+0.65, +3.79] | 99.3% | 49.1% | 49.1% | 100.0% |
| 1992-2001 | 40% | +2.24% | +2.22% [-0.59, +4.74] | 94.5% | 32.9% | 32.9% | 100.0% |
| 2002-2007 | 80% | -3.99% | -3.95% [-5.75, -2.38] | 100.0% | 71.6% | 71.6% | 100.0% |
| 2002-2007 | 60% | -3.99% | -3.78% [-6.75, -1.47] | 99.9% | 41.1% | 41.1% | 100.0% |
| 2002-2007 | 40% | -3.99% | -3.78% [-8.89, -0.31] | 98.6% | 28.1% | 28.1% | 100.0% |
| 2008-2015 | 80% | +3.98% | +4.09% [+2.58, +5.56] | 100.0% | 93.3% | 93.3% | 100.0% |
| 2008-2015 | 60% | +3.98% | +4.14% [+1.91, +6.44] | 99.9% | 73.5% | 73.5% | 100.0% |
| 2008-2015 | 40% | +3.98% | +4.24% [+0.65, +7.79] | 99.3% | 52.7% | 52.7% | 100.0% |
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/figures/h2_car_subsampling_contrast_histograms.png
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/figures/h3_car_subsampling_contrast_histograms.png
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_car_subsampling_summary.md
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_car_subsampling_objects.rds
