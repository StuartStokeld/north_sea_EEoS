# Spec A on CAR — Task 1 identifiability diagnostic

**GATE: CLEAR**

Task 1 clears: proceed to Task 2 (CAR+lag permutation bootstrap).

## Rho

- Primary CAR rho: **0.131030** (99.8% of admissible upper bound)
- CAR+lag rho: **0.130980** (99.8% of admissible upper bound)
- Δ rho: **-0.000050**

## cor(FP_between_lag, CAR BLUPs)

- vs primary-CAR BLUPs: **-0.1790**
- vs CAR+lag BLUPs: **-0.1541**

## FP_between_lag phase SEs (CAR+lag)

| Phase | est | SE | SE / FP_between SE | SE / RE Spec A lag SE |
|-------|-----|----|--------------------|------------------------|
| 1985-1991 | -0.0201 | 0.0230 | 1.48 | NA |
| 1992-2001 | -0.0365 | 0.0221 | 1.50 | NA |
| 2002-2007 | -0.0101 | 0.0228 | 1.47 | NA |
| 2008-2015 | +0.0445 | 0.0220 | 1.46 | NA |

- Warnings: none
- Fit time: 0.30 sec

## Outputs

- `/Users/stuartstokeld/Projects/north_sea_EEoS/outputs/primary_model_v2_spec_a_car.rds`
- `/Users/stuartstokeld/Projects/north_sea_EEoS/outputs/spec_a_car_identifiability.csv`

