# FP_between spatial confounding bootstrap (CAR) — summary

Model-appropriate spatial confounding check for H2 under the **CAR** primary
specification used for reported H2 spatial contrasts.

- Formula: `abs_residual ~ FP_between * phase_v2 + FP_within * phase_v2 +      adjacency(1 | stat_rec)` (REML, spaMM::fitme)
- Phase scheme: **phase_v2** (`phase_v2`)
- Phase levels: 1985-1991 / 1992-2001 / 2002-2007 / 2008-2015
- Adjacency: loaded from h2h3_car_adjacency.rds$adjMatrix; confirmed identical to phase_v2_reporting_model_objects.rds$adjMatrix

The superseded RE `(1 | stat_rec)` bootstrap is archived at
`exploratory/pipeline/permutation_bootstrap_FP_between_RE.R` /
`exploratory/outputs/permutation_bootstrap_FP_between_RE_*`.

## Settings

- Seed: `42`
- `n_boot`: 1000
- `n_failed` (error / non-finite; **not dropped**): 0
- `n_ok`: 1000
- Cores: 1
- Runtime: 150.5 sec (0.15 sec/replicate; 2.51 min total)
- Rectangles: 158; hauls: 8938
- Observed CAR source: `primary_model_v2.rds$fit_wb_car_v2`
- adjMatrix source: `/Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2h3_car_adjacency.rds`

### Matched permutation procedure

For each of the replicates: **one global shuffle** of rectangle-level
`FP_between` → **one CAR refit** → **one `fixef()` extract** recording the
reference-phase main effect and the three `FP_between:phase_v2` interaction
increments (phase slopes = main + interaction). Adjacency matrix fixed.

## Observed H2 coefficients (CAR)

- Reference-phase main effect `FP_between` (1985-1991): **+0.000804** (SE 0.012057; 95% CI [-0.022828, 0.024436]; p = 0.9468)

Phase-specific `FP_between` slopes (presented H2 effects under CAR):

- 1985-1991: **+0.000804** (SE 0.012057; 95% CI [-0.022828, 0.024436]; p = 0.9468)
- 1992-2001: **-0.022576** (SE 0.011523; 95% CI [-0.045160, 0.000008]; p = 0.05008)
- 2002-2007: **-0.001649** (SE 0.011944; 95% CI [-0.025059, 0.021761]; p = 0.8902)
- 2008-2015: **+0.035887** (SE 0.011622; 95% CI [0.013109, 0.058666]; p = 0.002015)

## Presentation table (CAR)

| Phase | H2 (`FP_between`) coefficient — CAR | Spatially confounded? |
|---|---|---|
| 1985-1991 | +0.001 | No |
| 1992-2001 | -0.023 | Yes |
| 2002-2007 | -0.002 | No |
| 2008-2015 | +0.036 | Yes |

**Spatially confounded** = Yes if the observed coefficient falls outside the
null distribution's 95% interval.

## Null distribution vs observed (CAR)

| Target | Observed | Null mean | Null SD | Null IQR | Null 2.5% | Null 97.5% | Empirical p | Inside null 95%? |
|--------|----------|-----------|---------|----------|-----------|------------|-------------|------------------|
| FP_between (reference-phase main effect, 1985-1991) | +0.000804 | -0.000367 | 0.009386 | 0.013039 | -0.016685 | 0.018681 | 0.9351 | yes |
| Phase 1985-1991 FP_between slope | +0.000804 | -0.000367 | 0.009386 | 0.013039 | -0.016685 | 0.018681 | 0.9351 | yes |
| Phase 1992-2001 FP_between slope | -0.022576 | -0.000403 | 0.008483 | 0.011817 | -0.016469 | 0.016130 | 0.01299 | no |
| Phase 2002-2007 FP_between slope | -0.001649 | -0.000510 | 0.008070 | 0.010740 | -0.016295 | 0.014998 | 0.8332 | yes |
| Phase 2008-2015 FP_between slope | +0.035887 | -0.000028 | 0.008943 | 0.012037 | -0.018104 | 0.018573 | 0.000999 (< 0.001) | no |

## Interpretation

Rule:

- Observed coefficient **inside** the permutation null 95% interval → H2 effect does
  not depend on the spatial arrangement of `FP_between`; no evidence that the
  CAR spatial term and `FP_between` are substituting for one another.
- Observed coefficient **outside** the null 95% interval → CAR spatial term and
  `FP_between` compete for the same spatial signal under the real map; reported H2
  is at least partly attributable to that overlap.

Per-target statements:

### FP_between (reference-phase main effect, 1985-1991)

- Direction: permutation null closer to zero than observed (spatial arrangement strengthens |coef|)
- Empirical p = 0.9351; inside null 95% = TRUE
- H2 effect does not depend on the spatial arrangement of FP_between. No evidence the CAR spatial intercept and FP_between are substituting for one another. Reported effect is not an artifact of spatial confounding.

### Phase 1985-1991 FP_between slope

- Direction: permutation null closer to zero than observed (spatial arrangement strengthens |coef|)
- Empirical p = 0.9351; inside null 95% = TRUE
- H2 effect does not depend on the spatial arrangement of FP_between. No evidence the CAR spatial intercept and FP_between are substituting for one another. Reported effect is not an artifact of spatial confounding.

### Phase 1992-2001 FP_between slope

- Direction: permutation null closer to zero than observed (spatial arrangement strengthens |coef|)
- Empirical p = 0.01299; inside null 95% = FALSE
- The CAR spatial intercept and FP_between are competing for the same spatial signal when FP_between's real spatial arrangement is present. The reported H2 effect is at least partly attributable to this overlap, not purely to the fishing-pressure effect itself.

### Phase 2002-2007 FP_between slope

- Direction: permutation null closer to zero than observed (spatial arrangement strengthens |coef|)
- Empirical p = 0.8332; inside null 95% = TRUE
- H2 effect does not depend on the spatial arrangement of FP_between. No evidence the CAR spatial intercept and FP_between are substituting for one another. Reported effect is not an artifact of spatial confounding.

### Phase 2008-2015 FP_between slope

- Direction: permutation null closer to zero than observed (spatial arrangement strengthens |coef|)
- Empirical p = 0.000999 (< 0.001); inside null 95% = FALSE
- The CAR spatial intercept and FP_between are competing for the same spatial signal when FP_between's real spatial arrangement is present. The reported H2 effect is at least partly attributable to this overlap, not purely to the fishing-pressure effect itself.

## Headline

**Headline (phase-specific H2 slopes, phase_v2, CAR):** at least one presented phase-specific `FP_between` slope falls outside its spatial-permutation null 95% interval under the CAR model, indicating that the reported H2 effect depends on the real spatial arrangement of fishing pressure and is at least partly entangled with the CAR spatial term's signal.

## Outputs

- Results CSV: `/Users/stuartstokeld/Projects/north_sea_EEoS/outputs/permutation_bootstrap_FP_between_CAR_results.csv`
- Null figure: `/Users/stuartstokeld/Projects/north_sea_EEoS/outputs/figures/permutation_bootstrap_FP_between_CAR_null.png`
- Run log: `/Users/stuartstokeld/Projects/north_sea_EEoS/outputs/permutation_bootstrap_FP_between_CAR_run_log.md`
- Session info: `/Users/stuartstokeld/Projects/north_sea_EEoS/outputs/permutation_bootstrap_FP_between_CAR_sessionInfo.txt`

