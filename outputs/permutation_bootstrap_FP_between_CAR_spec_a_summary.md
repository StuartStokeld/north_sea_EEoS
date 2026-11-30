# FP_between spatial confounding bootstrap — CAR Spec A summary

Formula: `abs_residual ~ FP_between * phase_v2 + FP_between_lag * phase_v2 +      FP_within * phase_v2 + adjacency(1 | stat_rec)`

Each replicate: shuffle rectangle-level `FP_between`, **recompute 
`FP_between_lag` from the shuffled map** (fixed KNN k=4), refit CAR+lag.

- Seed: `42`; n_boot: 1000; n_failed: 0; n_ok: 1000; cores: 4; runtime: 41.0 sec
- Probe sec/rep: 0.23; projected vs CAR-alone ~58s/4-core baseline

## Comparison vs CAR-alone

| Phase | CAR-alone obs | CAR-alone confounded? | CAR+lag obs | Null 2.5% | Null 97.5% | CAR+lag confounded? |
|-------|---------------|------------------------|-------------|-----------|------------|---------------------|
| 1985-1991 | +0.0008 | No | +0.0108 | -0.0198 | 0.0204 | No |
| 1992-2001 | -0.0226 | Yes | -0.0012 | -0.0181 | 0.0186 | No |
| 2002-2007 | -0.0016 | No | +0.0021 | -0.0177 | 0.0172 | No |
| 2008-2015 | +0.0359 | Yes | +0.0032 | -0.0195 | 0.0191 | No |

## Headline

**Headline (CAR Spec A):** lag term clears all CAR-alone confounded phases (1992-2001, 2008-2015).

## Routing hint (Task 3)

Task 3 branch A candidate: promote Spec A (CAR-scoped) as mechanism check.

## Outputs

- `/Users/stuartstokeld/Projects/north_sea_EEoS/outputs/permutation_bootstrap_FP_between_CAR_spec_a_results.csv`
- `/Users/stuartstokeld/Projects/north_sea_EEoS/outputs/permutation_bootstrap_FP_between_CAR_spec_a_summary.md`
- `/Users/stuartstokeld/Projects/north_sea_EEoS/outputs/permutation_bootstrap_FP_between_CAR_vs_CAR_spec_a.csv`

