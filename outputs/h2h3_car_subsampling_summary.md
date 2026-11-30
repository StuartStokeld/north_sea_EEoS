# H2/H3 CAR rectangle sub-sampling sensitivity

Refit of the canonical shared CAR model
`abs_residual ~ FP_between * phase_v2 + FP_within * phase_v2 + adjacency(1 | stat_rec)`
on global rectangle subsamples (adjacency matrix subset to retained rectangles).
Full-sample reference = `wb_car_v2` IQR gap-change from
`phase_v2_proportional_effects_H{2,3}.csv`.

H2 and H3 slopes are extracted from the same CAR refit on each subsample.

## Batch header

- Seed: 42 (paired with RE companion seed blocks)
- Iterations per retention level: 1000
- Retention levels: 80%, 60%, 40%
- Single-fit benchmark (80%): 0.282 sec
- Total batch runtime: 275.8 sec (4.60 min)
- Minimum realized thinnest-phase rectangle count at 40% retention: 61
- IQR convention: fixed full-sample `IQR(FP_between)` + phase-specific `IQR(FP_within)` + fixed phase baselines

### Convergence / exclusions by retention

| Retention | Attempted | Converged | Excluded | % excluded | Singular/boundary warns | Iters with isolates | Max isolates | Min thinnest-phase n_rect |
|---|---|---|---|---|---|---|---|---|
| 80% | 1000 | 1000 | 0 | 0.0% | 0 | 34 | 1 | 124 |
| 60% | 1000 | 1000 | 0 | 0.0% | 0 | 421 | 4 | 93 |
| 40% | 1000 | 1000 | 0 | 0.0% | 0 | 940 | 9 | 61 |

Isolates are logged (`n_isolates`, `min_degree`) but do **not** alone exclude
an iteration; exclusion is optimizer/extract failure only.

## H2 (`FP_between`, `wb_car_v2`)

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

## H3 (`FP_within`, `wb_car_v2`)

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

## Figures

- H2: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/figures/h2_car_subsampling_contrast_histograms.png
- H3: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/figures/h3_car_subsampling_contrast_histograms.png

### Notes

- Match rule: same sign as canonical full-sample IQR contrast **and** same significance call (p < 0.05) as the full-sample CAR phase slope.
- Paired rectangle draws with `run_h2h3_rectangle_subsampling_refit.R` (same SEED blocks).

