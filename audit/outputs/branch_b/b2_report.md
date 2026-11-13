## (a) Share of negative residuals (ln B_obs − ln B_pred < 0, i.e. EEoS over-predicts)

| set | hauls | share_negative_residual |
|---|---|---|
| H1 hauls | 10399 | 0.9917 |
| H2/H3 hauls | 8938 | 0.9907 |

## (b) Primary CAR slopes, signed vs absolute residual (B2)

| component | phase | signed residual | abs_residual (primary) |
|---|---|---|---|
| FP_between | 1985-1991 | -0.0009 (0.0123) p_bonf 1 | +0.0008 (0.0121) p_bonf 1 |
| FP_between | 1992-2001 | +0.0222 (0.0118) p_bonf 0.24 | -0.0226 (0.0115) p_bonf 0.2 |
| FP_between | 2002-2007 | +0.0008 (0.0122) p_bonf 1 | -0.0016 (0.0119) p_bonf 1 |
| FP_between | 2008-2015 | -0.0362 (0.0119) p_bonf 0.0091 ** | +0.0359 (0.0116) p_bonf 0.0081 ** |
| FP_within | 1985-1991 | -0.0271 (0.0088) p_bonf 0.0085 ** | +0.0287 (0.0087) p_bonf 0.0037 ** |
| FP_within | 1992-2001 | +0.0269 (0.0109) p_bonf 0.054 * | -0.0267 (0.0107) p_bonf 0.051 * |
| FP_within | 2002-2007 | -0.0264 (0.0107) p_bonf 0.055 * | +0.0262 (0.0106) p_bonf 0.052 * |
| FP_within | 2008-2015 | +0.0232 (0.0077) p_bonf 0.011 ** | -0.0227 (0.0076) p_bonf 0.011 ** |

`*` raw p < 0.05; `**` Bonferroni p < 0.05 (×4 per family).

## (c) H1 metrics on the FishGlob-matched hauls (filter, no refit)

| set | hauls | log_r2_1to1 | pearson_r | mean_log_bias | bias_removed_r2 | median_Bpred_over_Bobs |
|---|---|---|---|---|---|---|
| B2 all hauls | 10399 | 0.5630 | 0.9910 | -0.7682 | 0.9410 | 2.154 |
| B2, FishGlob-matched hauls (filter) | 10165 | 0.5584 | 0.9909 | -0.7710 | 0.9406 | 2.161 |

B2 hauls without FishGlob B_obs: 234 (by country below; by country × year in `b2_extra_hauls_by_country_year.csv`).

| Country | hauls |
|---|---|
| FR | 232 |
| SE | 2 |

## (d) B2 / FishGlob B_obs (FishGlob as published, NA taxon weights counted as 0)

| hauls | p01 | p05 | p25 | median | p75 | p95 | p99 | share_0.9_1.1 | share_gt_1.5 | share_lt_0.67 |
|---|---|---|---|---|---|---|---|---|---|---|
| 10165 | 0.6689 | 0.7677 | 0.8645 | 0.9112 | 0.9591 | 1.024 | 1.071 | 0.5611 | 0.00423 | 0.009838 |

| Country | hauls | median_ratio | p05 | p95 |
|---|---|---|---|---|
| DE | 2140 | 0.9191 | 0.7929 | 1.0150 |
| DK | 1034 | 0.9070 | 0.7490 | 1.0550 |
| FR | 1555 | 0.8992 | 0.7472 | 1.0100 |
| GB | 431 | 0.9229 | 0.7802 | 1.0250 |
| GB-SCT | 895 | 0.9269 | 0.7807 | 1.0070 |
| NL | 1816 | 0.9393 | 0.7993 | 1.0450 |
| NO | 974 | 0.9118 | 0.7547 | 1.0200 |
| SE | 1320 | 0.8789 | 0.7428 | 0.9634 |

## (e) F-A11 entries (SL / untyped / other records used as TL), share in the B2 H1 hauls

| entries | share_individuals | share_B2_biomass | hauls_with_any | max_share_of_one_haul_biomass |
|---|---|---|---|---|
| 8 | 4.413e-05 | 8.9e-05 | 103 | 0.6214 |

| accepted_name | fallback_level | Type | a_final | b_final | individuals | hauls | share_individuals | share_biomass |
|---|---|---|---|---|---|---|---|---|
| Gymnammodytes semisquamatus | type_unknown | NA | 0.00060 | 3.476 | 20.0 | 6 | 3.168e-07 | 8.674e-05 |
| Pomatoschistus lozanoi | SL_needs_conversion | SL | 0.01024 | 3.000 | 2621.0 | 39 | 4.152e-05 | 1.256e-06 |
| Ciliata septentrionalis | SL_needs_conversion | SL | 0.00890 | 3.131 | 129.5 | 52 | 2.051e-06 | 5.612e-07 |
| Coryphaenoides rupestris | SL_needs_conversion | SL | 0.00164 | 3.000 | 4.0 | 4 | 6.337e-08 | 3.927e-07 |
| Lycodes gracilis | SL_needs_conversion | SL | 0.00355 | 3.000 | 10.0 | 2 | 1.584e-07 | 4.536e-08 |
| Artediellus atlanticus | other_review | NG | 0.07630 | 2.107 | 1.0 | 1 | 1.584e-08 | 1.413e-09 |
| Pterycombus brama | SL_needs_conversion | SL | 0.03837 | 3.000 | 0.0 | 0 | 0.000e+00 | 0.000e+00 |
| Gaidropsarus argentatus | SL_needs_conversion | SL | 0.01009 | 3.000 | 0.0 | 0 | 0.000e+00 | 0.000e+00 |

