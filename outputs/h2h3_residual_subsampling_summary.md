# H2/H3 residual sub-sampling sensitivity

Each iteration keeps 80% of rectangles present in a phase (uniform, without replacement), then **recomputes** the headline IQR contrast (25th-vs-75th FP shift → % gap change) via OLS on haul-level EEoS residuals from those rectangles. **No mixed-model refit.**

- Iterations: 1000
- Seed: 42
- Keep fraction: 0.80 (drop 20%)
- Runtime: 9.4 sec

## H2 (`FP_between`)

Full-sample reference: `wb_car_v2` slopes × IQR(`FP_between`) gap-change from `phase_v2_proportional_effects_H2.csv`.

| phase | full-sample contrast | direction | full p | full sig | subsample median | p2.5 | p97.5 | % sign match | % sign+sig match | n_ok |
|---|---|---|---|---|---|---|---|---|---|---|
| 1985-1991 | -0.28% | widened | 0.9468 | N | +5.92% | +1.79% | +10.21% | 0.5% | 0.5% | 1000 |
| 1992-2001 | +7.18% | closed | 0.0501 | N | +10.21% | +6.58% | +14.07% | 100.0% | 0.0% | 1000 |
| 2002-2007 | +0.55% | closed | 0.8902 | N | +5.56% | +1.76% | +9.01% | 99.7% | 21.8% | 1000 |
| 2008-2015 | -13.01% | widened | 0.0020 | Y | -5.81% | -9.34% | -2.78% | 100.0% | 84.6% | 1000 |

## H3 (`FP_within`)

Full-sample reference: `wb_car_v2` slopes × phase IQR(`FP_within`) from `phase_v2_proportional_effects_H3.csv`. Part B match rule uses nominal α = 0.05 on raw model slopes (stability check). Part A FWER for H3 is in `h3_multiplicity_correction_summary.md` (separate m = 4 family).

| phase | full-sample contrast | direction | full p | full sig | subsample median | p2.5 | p97.5 | % sign match | % sign+sig match | n_ok |
|---|---|---|---|---|---|---|---|---|---|---|
| 1985-1991 | -5.43% | widened | 0.0009 | Y | -7.31% | -9.90% | -4.42% | 100.0% | 99.8% | 1000 |
| 1992-2001 | +2.24% | closed | 0.0127 | Y | -1.13% | -2.58% | +0.12% | 3.7% | 0.0% | 1000 |
| 2002-2007 | -3.99% | widened | 0.0131 | Y | -0.71% | -2.52% | +1.20% | 76.6% | 0.4% | 1000 |
| 2008-2015 | +3.98% | closed | 0.0028 | Y | +3.58% | +1.78% | +5.33% | 100.0% | 75.4% | 1000 |

## Figures

- H2: `/Users/stuartstokeld/Projects/north_sea_EEoS/outputs/figures/h2_residual_subsampling_contrast_histograms.png`
- H3: `/Users/stuartstokeld/Projects/north_sea_EEoS/outputs/figures/h3_residual_subsampling_contrast_histograms.png`

### Notes

- Match rule: same sign as full-sample contrast **and** same significance call (p < 0.05 vs not) as the presented model slope.
- Subsample p-values are from OLS on EEoS residuals — a derived-statistic check, not a re-estimation of the mixed model.
- Prior Part B (glmmTMB refit after rectangle drop) is superseded; archive files may remain as `outputs/h2_rectangle_subsampling_*`.

