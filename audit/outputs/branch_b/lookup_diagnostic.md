# Lookup diagnostic: v3 (FishBase 26.06) vs v2 (May 2026), no model fits

Branch `fix/audit-data-definitions`, 13 Nov 2026. Hauls: the 10,172 kept 30-min hauls that FishGlob also has (B1 haul
set). Same species pool rule, ICES midpoints and DataType conversion as the pipeline. Script:
`audit/scripts/lookup_diagnostic.R`. Tables: `lookup_diag_*.csv`.

## Per-haul v3/v2 ratios (`lookup_diag_ratios.csv`)

| Quantity | Median | 5th pct | 95th pct | Share within 0.95–1.05 |
|---|---|---|---|---|
| E_raw (Σ n·m^0.75) | 1.000 | 0.993 | 1.020 | 97.9% |
| m_min | 1.000 | 0.488 | 1.090 | 66.1% |
| E (EEoS input) = E_raw / m_min^0.75 | 1.000 | 0.935 | 1.729 | 66.2% |
| E_raw / m_min | 1.000 | 0.915 | 2.076 | 64.9% |
| S | 1.000 | 1.000 | 1.182 | 55.3% |

E changes through m_min. In 1,470 hauls (14.5%) the m_min species switches; in 1,087 of them the new m_min species
is one v2 dropped for lack of coefficients (*Syngnathus*, *Argentina sphyraena*, *Callionymus maculatus*, gobies;
`lookup_diag_mmin_species_*.csv`).

## EEoS solve under both lookups (B1 B_obs, so B_obs is identical; `lookup_diag_h1_by_lookup.csv`)

| | Hauls | 1:1 log R² | Pearson r | Mean log bias | Bias-removed R² | Median B_pred/B_obs |
|---|---|---|---|---|---|---|
| v2 | 10,165 | 0.6544 | 0.9865 | −0.664 | 0.9332 | 1.969 |
| v3 | 10,165 | 0.6514 | 0.9863 | −0.667 | 0.9333 | 1.975 |

B_pred v3/v2: median 0.999, 5th–95th percentile 0.974–1.057, 93.8% within 0.95–1.05. Lower m_min and higher
normalised E largely cancel in B_pred = (dimensionless biomass) × m_min.

## Structure against fishing pressure (8,665 H2/H3 hauls; `lookup_diag_bpred_ratio_structure_by_phase.csv`)

ln(B_pred v3/v2):

| Phase | Median | r FP_between (p) | ρ FP_between | r FP_within (p) | ρ FP_within |
|---|---|---|---|---|---|
| 1985–1991 | −0.0001 | −0.040 (0.063) | 0.014 | 0.040 (0.062) | −0.023 |
| 1992–2001 | −0.0010 | −0.005 (0.79) | 0.004 | −0.008 (0.67) | 0.011 |
| 2002–2007 | −0.0016 | 0.074 (0.002) | −0.007 | 0.059 (0.013) | 0.013 |
| 2008–2015 | −0.0007 | 0.075 (0.0006) | 0.044 | **0.111 (5e-7)** | 0.054 |

The share of hauls whose E changes by more than 5% rises from 18% (1985–91) to 40% (2008–15). The Pearson
correlations are driven by a tail (Spearman ≤ 0.054). The only |r| > 0.1 is FP_within in 2008–2015. Its effect on the
primary slopes, measured by the B2-v2 vs B2 runs, is in `lookup_effect_car_slopes.csv` and
`outputs/audit_fix_comparison.md`.
