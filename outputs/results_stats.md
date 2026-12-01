# Results statistics (B2, current method)

B2 = in-house B_obs (Σ raw count × a·L^b from DATRAS HL), FishBase 26.06 LW lookup (v3), exactly-30-min hauls,
H2/H3 response |ln B_obs − ln B_pred|, one shared CAR model for H2 and H3. Branch `fix/audit-data-definitions`.

Sources:
- `B2/` = `outputs/` (the B2 run; identical to the variant run in `outputs/variants/B2/`).
- `RS/` = `outputs/results_stats/`, written by `pipeline/run_results_stats.R` from the saved H1 and H2/H3 objects. Used
  only where no other pipeline output holds the number. Section G (`G_*.csv`) holds the pooled slopes, CAR fitted
  lines, trawling hours and basin fishing pressure (a rectangle-year without a Couce record, 42E8 and 47E7 in 2009 and
  47E7 in 2011, counts as 0 hours; `basin_fp_records_only` leaves them out: 2009 +0.10, 2011 +0.05) and the per-haul
  analysis set that the H2/H3 figures read.
- Sensitivities (section F): `outputs/fp_weighting_sensitivity/` (`pipeline/run_fp_weighting_sensitivity.R`) and
  `outputs/lw_lookup_sensitivity/` (`pipeline/run_lw_lookup_sensitivity.R`).

Numbers are rounded for reading; the files hold full precision.

---

## A. Sample and headline

| Statistic | Value | Source (file → column) |
|---|---|---|
| H1 hauls | 10,399 | `B2/h1_model_comparison.csv` → `n` (row `eeos_biomass`) |
| H1 rectangles | 194 | `RS/A_sample.csv` → `rectangles` (set H1) |
| H2/H3 hauls | 8,938 | `B2/h2h3_wb_model_fit.csv` → `n_hauls` |
| H2/H3 rectangles | 158 | `B2/h2h3_wb_model_fit.csv` → `n_rectangles` |
| Years (H1 and H2/H3) | 31 years, 1985–2015 | `RS/A_sample.csv` → `n_years`, `first`, `last` |
| H2/H3 hauls per phase | 1985–91: 2,464; 1992–2001: 2,683; 2002–07: 1,744; 2008–15: 2,047 | `B2/phase_v2_reporting_model_objects.rds` → `data$phase_v2` (table) |

H1 → H2/H3 drop (10,399 → 8,938): hauls outside the 158 rectangles with Couce fishing effort and full panel
coverage.

---

## B. H1: EEoS vs observed biomass (strict 1:1, ln scale)

| Statistic | Value | Source (file → column) |
|---|---|---|
| Pearson r (ln B_pred vs ln B_obs) | 0.9910 | `RS/B_h1_metrics.csv` → `pearson_r_log`; `RS/E_h1_fishglob_matched.csv` → `pearson_r` (row "all H1 hauls") |
| Pearson r² | 0.9820 | `B2/h1_model_comparison.csv` → `cor2` (row `eeos_biomass`) |
| 1:1 log R² (1 − SS_res/SS_tot) | 0.5630 | `B2/h1_model_comparison.csv` → `log_r2` (row `eeos_biomass`) |
| Mean log bias, mean(ln B_obs − ln B_pred) | −0.768 (B_pred ≈ e^0.768 = 2.16× B_obs on the geometric mean) | `RS/B_h1_metrics.csv` → `mean_log_bias` |
| Bias-removed R² (1 − SS(r − r̄)/SS_tot) | 0.9410 | `RS/B_h1_metrics.csv` → `bias_removed_r2` |
| Median B_pred/B_obs | 2.154 | `B2/h1_model_comparison.csv` → `median_ratio` (row `eeos_biomass`) |
| Hauls over-predicted (B_pred > B_obs) | 99.17% (10,313 / 10,399) | `RS/B_h1_metrics.csv` → `share_overpredicted`, `n_overpredicted` |
| Productivity baseline (ln(E × m_min) vs ln B_obs): 1:1 log R² | 0.4000 | `B2/h1_model_comparison.csv` → `log_r2` (row `productivity_1to1`) |
| Productivity baseline: Pearson r² | 0.9507 | `B2/h1_model_comparison.csv` → `cor2` (row `productivity_1to1`) |

**Primary null.** The EEoS predictions are held fixed, and ln B_obs is redrawn uniformly over the central 95% range of
observed ln B_obs: [9.198, 14.138]. This is method `uniform_log_b_95`, chosen because ln B_obs is peaked (IQR/range
0.125). The test statistic is the 1:1 log R².

| Statistic | Value | Source (file → column) |
|---|---|---|
| Observed log R² | 0.5630 | `B2/null_summary.rds` → `primary$T_obs` |
| Median null log R² | −1.43 | `B2/null_summary.rds` → `primary$null_median` |
| Null 95% interval | [−1.48, −1.38] | `B2/null_summary.rds` → `primary$null_q025`, `primary$null_q975` |
| Permutations | 999 (seed 42) | `B2/null_permutations.rds` → `n_perm`, `seed` |
| p (one-sided) | 0 of 999 null values ≥ observed; reported p = 0. With the +1 correction, p ≤ 0.001 | `B2/null_summary.rds` → `primary$p_value_one_sided`; formula `mean(T_null >= T_obs)` in `pipeline/R/h1_null_helpers.R:138` |
| Robustness null (shuffle B_obs) | median −1.80, 95% [−1.85, −1.76], p = 0 | `B2/null_summary.rds` → `robustness$*` |

**Median B_pred/B_obs by observed-biomass quartile** (`RS/B_h1_ratio_by_Bobs_quartile.csv`):

| Quartile | B_obs range (g) | Hauls | Median B_pred/B_obs | Share over-predicted |
|---|---|---|---|---|
| Q1 | 45 – 56,964 | 2,600 | 1.66 | 97.0% |
| Q2 | 56,964 – 124,750 | 2,600 | 2.00 | 99.8% |
| Q3 | 124,750 – 278,067 | 2,599 | 2.32 | 99.96% |
| Q4 | 278,067 – 13,978,942 | 2,600 | 2.87 | 100% |

Quartile boundaries come from `quantile(B_obs, c(0, .25, .5, .75, 1))`: columns `lower_boundary_g` and
`upper_boundary_g`.

---

## C. H2 and H3: primary CAR model

The model is `abs_residual ~ FP_between * phase_v2 + FP_within * phase_v2 + adjacency(1 | stat_rec)`, fitted by spaMM
`fitme` with REML on 8,938 hauls and 158 rectangles. It uses queen adjacency (`B2/h2h3_car_adjacency.rds`).

**Test statistic: z (Wald).** Each phase slope is a linear combination of the main effect and its interaction, with
SE from `vcov(fit)`. p is computed from the standard normal: `2 * pnorm(-|z|)` in
`pipeline/R/h2h3_within_between_helpers.R:241`. spaMM labels the ratio "t-value" but gives no denominator degrees of
freedom, so there is no t reference distribution to use. With 8,938 hauls the normal reference is the conventional
large-sample choice. However, FP_between varies only between the 158 rectangles, so the normal p for H2 may be
anti-conservative. The permutation test (section D) is the check on that.

Bonferroni: p_bonf = min(1, 4 × p_raw), within each family (H2 = 4 FP_between slopes; H3 = 4 FP_within slopes).

Sources:
- Slope, SE, z and p_raw: `B2/phase_v2_fp_slopes_by_phase.csv` → `fp_slope`, `fp_slope_se`, `statistic`, `p_value`
  (rows `model_id == wb_car_v2`).
- p_bonf: `RS/C_car_signed_vs_abs.csv` → `p_bonf` (response "abs_residual (primary)"), which equals 4 × `p_value`.

| Term | Phase | Slope | SE | z | p_raw | p_bonf | Passes (p_bonf < 0.05) |
|---|---|---|---|---|---|---|---|
| FP_between (H2) | 1985–1991 | +0.0008 | 0.0121 | 0.07 | 0.947 | 1 | no |
| FP_between (H2) | 1992–2001 | −0.0226 | 0.0115 | −1.96 | 0.0501 | 0.200 | no |
| FP_between (H2) | 2002–2007 | −0.0016 | 0.0119 | −0.14 | 0.890 | 1 | no |
| FP_between (H2) | 2008–2015 | +0.0359 | 0.0116 | 3.09 | 0.0020 | 0.0081 | **yes** |
| FP_within (H3) | 1985–1991 | +0.0287 | 0.0087 | 3.31 | 0.00093 | 0.0037 | **yes** |
| FP_within (H3) | 1992–2001 | −0.0267 | 0.0107 | −2.49 | 0.0127 | 0.0508 | no (raw p < 0.05) |
| FP_within (H3) | 2002–2007 | +0.0262 | 0.0106 | 2.48 | 0.0131 | 0.0523 | no (raw p < 0.05) |
| FP_within (H3) | 2008–2015 | −0.0227 | 0.0076 | −2.99 | 0.0028 | 0.0112 | **yes** |

**Pooled slopes (no phase interaction on the pooled term; same data, adjacency and REML;** `RS/G_pooled_slopes.csv`
→ `slope`, `se`, `z`, `p`**):**

| Term | Formula | Slope | SE | z | p |
|---|---|---|---|---|---|
| FP_between (H2) | `abs_residual ~ FP_between + FP_within * phase_v2 + adjacency(1 \| stat_rec)` | +0.0036 | 0.0109 | 0.33 | 0.744 |
| FP_within (H3) | `abs_residual ~ FP_between * phase_v2 + FP_within + adjacency(1 \| stat_rec)` | +0.0007 | 0.0043 | 0.15 | 0.877 |

The pooled FP_between fit is the one stored by `run_h2h3_phase_v2_reporting.R` (also in
`B2/phase_v2_pooled_between_coef.csv`, identical); the pooled FP_within fit is its mirror image, fitted in
`run_results_stats.R` section G. Neither pooled slope differs from zero: the phase-specific slopes of opposite sign
cancel when pooled. Fitted lines with fixed-effect 95% bands (other model-matrix columns at their means; phases
averaged by haul share for the pooled lines, the phase's own hauls for the phase lines) are in `RS/G_pooled_lines.csv`
and `RS/G_phase_lines.csv`; Figures 2, 3, S2 and S3 read them.

**Signed residual (diagnostic).** This is the same data, adjacency and formula, with response ln B_obs − ln B_pred
(`RS/C_car_signed_vs_abs.csv` → `slope`, `se`, `p_raw`, `p_bonf`).

| Term | Phase | Absolute: slope (p_bonf) | Signed: slope (SE) | Signed: p_raw | Signed: p_bonf |
|---|---|---|---|---|---|
| FP_between | 1985–1991 | +0.0008 (1) | −0.0009 (0.0123) | 0.944 | 1 |
| FP_between | 1992–2001 | −0.0226 (0.200) | +0.0222 (0.0118) | 0.0588 | 0.235 |
| FP_between | 2002–2007 | −0.0016 (1) | +0.0008 (0.0122) | 0.945 | 1 |
| FP_between | 2008–2015 | +0.0359 (0.0081) | −0.0362 (0.0119) | 0.0023 | 0.0091 |
| FP_within | 1985–1991 | +0.0287 (0.0037) | −0.0271 (0.0088) | 0.0021 | 0.0085 |
| FP_within | 1992–2001 | −0.0267 (0.0508) | +0.0269 (0.0109) | 0.0135 | 0.0540 |
| FP_within | 2002–2007 | +0.0262 (0.0523) | −0.0264 (0.0107) | 0.0138 | 0.0550 |
| FP_within | 2008–2015 | −0.0227 (0.0112) | +0.0232 (0.0077) | 0.0027 | 0.0108 |

Every signed slope is the mirror image of the absolute slope, with near-equal size and the same Bonferroni
outcome. This is expected because 99.1% of H2/H3 residuals are negative (99.2% of H1 residuals; `RS/B_share_negative_residual.csv`). In this sample, a
larger |residual| means a larger over-prediction.

**Fit summary of the shared CAR model** (`RS/C_car_variance_r2.csv`):

| Statistic | Value | Column |
|---|---|---|
| CAR spatial parameter ρ | 0.1310 (admissible range −0.263 to 0.1317; at 99.5% of the upper bound) | `rho`, `rho_lower`, `rho_upper`, `rho_share_of_upper` |
| λ (CAR scale variance) | 0.00925 | `lambda` |
| φ (residual variance) | 0.0640 | `phi_residual_var` |
| Mean marginal variance of the rectangle effect | 0.0251 | `mean_marginal_var_rect_effect` |
| Variance of the fixed-effect predictions | 0.00196 | `var_fixed` |
| Marginal R² | 0.022 | `r2_marginal` |
| Conditional R² | 0.297 | `r2_conditional` |
| REML log-likelihood | −621.1 | `logLik_REML` |

How the R² values were computed: they are Nakagawa–Schielzeth R² adapted to the CAR random effect.
- σ²_f = var(Xβ̂).
- σ²_s = the mean, over hauls, of diag(λ(I − ρW)⁻¹) at each haul's rectangle. This is spaMM's adjacency covariance;
  its marginal variance differs between rectangles, so the haul-weighted mean is used.
- σ²_e = φ.
- R²_m = σ²_f / (σ²_f + σ²_s + σ²_e) and R²_c = (σ²_f + σ²_s) / (σ²_f + σ²_s + σ²_e).

No pipeline output gives an R² for the CAR model. For comparison, the glmmTMB random-intercept intermediate fit (with
original phases) gives a marginal R² of 0.021 and a conditional R² of 0.232 (`B2/h2h3_wb_model_fit.csv` →
`r2_marginal`, `r2_conditional`). The "Marginal R² ≈ 0.051" in the CLAUDE.md headline is that glmmTMB statistic from
the pre-fix run; it is not a statistic of the shared CAR model.

**Plain-language reading of the significant slopes.** Over-prediction applies to 99% of hauls, so a larger |residual|
means a larger over-prediction.
- **H2, 2008–2015 (+0.036):** rectangles with higher chronic (long-run mean) fishing pressure had a larger EEoS
  over-prediction of haul biomass.
- **H3, 1985–1991 (+0.029):** in years when a rectangle was fished more than its own long-run average, EEoS
  over-predicted more.
- **H3, 2008–2015 (−0.023):** in years when a rectangle was fished more than its own long-run average, EEoS
  over-predicted less. This is the opposite direction to 1985–1991.

---

## D. Robustness

Run on 14 Nov 2026 with `EEOS_OUTPUT_DIR=outputs/variants/B2` (the outputs are identical to `outputs/`; run logs
are the `*_run_log.md` files next to each output). Every script exited 0. Run times:

| Script | Run time |
|---|---|
| CAR permutation | 147 s |
| CAR rectangle subsampling | 285 s |
| kNN weights + CAR + lag | 2 s |
| Lag permutation | 43 s |

### Subsampling (CAR, rectangles retained at 80 / 60 / 40%, 1,000 draws each, seed 42)

Each draw keeps a random share of the 158 rectangles and all of their hauls, then refits the shared CAR model.
- Convergence was 1,000 / 1,000 at every retention level, with no singular or boundary warnings.
  Source: `B2/h2h3_car_subsampling_convergence_by_retention.csv` → `n_converged`, `n_singular_or_boundary_warn`.
- **Sign** = % of converged fits whose phase slope has the same sign as the full-sample slope.
- **Sign + p < 0.05** = same sign *and* raw p < 0.05 in the subsample (your definition).
  Source: `RS/D_subsampling_sign_p05.csv` → `pct_sign_match`, `pct_sign_match_and_p05`, recomputed from
  `B2/h2h3_car_subsampling_iterations.csv`. The pipeline's own `pct_sign_and_sig_match`
  (`B2/h2h3_car_subsampling_summary_H2.csv` / `_H3.csv`) means same sign *and the same significance status as the full
  sample*. For phases that are significant in the full sample the two definitions agree. For non-significant phases
  they do not (see code note 6).

| Term | Phase | Full slope (p_raw) | Sign 80% | Sign 60% | Sign 40% | Sign + p<0.05, 80% | 60% | 40% |
|---|---|---|---|---|---|---|---|---|
| FP_between (H2) | 1985–1991 | +0.0008 (0.947) | 24.1 | 23.9 | 25.4 | 0.0 | 0.2 | 0.2 |
| FP_between (H2) | 1992–2001 | −0.0226 (0.0501) | 100 | 99.8 | 98.2 | 70.2 | 64.3 | 53.6 |
| FP_between (H2) | 2002–2007 | −0.0016 (0.890) | 84.7 | 83.9 | 81.2 | 2.6 | 6.3 | 9.4 |
| FP_between (H2) | **2008–2015** | +0.0359 (0.0020) | 100 | 99.6 | 95.6 | 70.5 | 40.5 | 23.4 |
| FP_within (H3) | **1985–1991** | +0.0287 (0.00093) | 100 | 99.1 | 96.3 | 92.9 | 74.0 | 55.4 |
| FP_within (H3) | 1992–2001 | −0.0267 (0.0127) | 99.9 | 99.3 | 94.5 | 69.5 | 49.1 | 32.9 |
| FP_within (H3) | 2002–2007 | +0.0262 (0.0131) | 100 | 99.9 | 98.6 | 71.6 | 41.1 | 28.1 |
| FP_within (H3) | **2008–2015** | −0.0227 (0.0028) | 100 | 99.9 | 99.3 | 93.3 | 73.5 | 52.7 |

Bold = passes Bonferroni in the full model. n converged = 1,000 for every cell (`RS/D_subsampling_sign_p05.csv` →
`n_converged`).

Reading the table:
- The FP_between 1985–91 slope is near zero, so its sign is essentially random. At 24% the sign agreement is
  actually below 50%: subsamples lean towards a negative slope (subsample median gap-change +1.9 to +4.1%).
- The two Bonferroni-significant H3 slopes are the most stable: same sign in ≥ 96% of fits, and significant in 93% of
  fits at 80% retention.
- The H2 2008–15 slope keeps its sign (≥ 96%), but its significance drops quickly with rectangle loss: 71% → 41% →
  23%.

### Permutation of FP_between across rectangles (H2; CAR; 1,000 permutations, seed 42)

FP_between is shuffled among rectangles and the shared CAR model is refitted. 1,000 / 1,000 permutations converged.
- Source: `B2/permutation_bootstrap_FP_between_CAR_summary.md` ("Null distribution vs observed").
- Per-permutation slopes: `B2/permutation_bootstrap_FP_between_CAR_results.csv` → `slope_<phase>`.
- `n_ok`, `n_failed`: the `metadata` row of the same file.

| Phase | Observed slope | Null 95% interval | Permutation p | Outside null? |
|---|---|---|---|---|
| 1985–1991 | +0.0008 | [−0.0167, +0.0187] | 0.935 | no |
| 1992–2001 | −0.0226 | [−0.0165, +0.0161] | 0.013 | **yes** |
| 2002–2007 | −0.0016 | [−0.0163, +0.0150] | 0.833 | no |
| 2008–2015 | +0.0359 | [−0.0181, +0.0186] | 0.001 (0 of 1,000 null values as extreme; the script reports (0+1)/(1000+1)) | **yes** |

The 2008–15 slope that passes Bonferroni in the model also lies outside its permutation null. The 1992–2001 slope
(model p_raw 0.0501, not significant) is outside its null too.

### Spatial lag (CAR + kNN k = 4 lag of FP_between; Spec A)

The model is `abs_residual ~ (FP_between + FP_between_lag) * phase_v2 + FP_within * phase_v2 + adjacency(1|stat_rec)`,
where `FP_between_lag` is the row-standardised mean FP_between of the 4 nearest rectangles.
- Identifiability gate: CLEAR. ρ = 0.1310 (0.1310 in the primary model). The largest lag-to-FP_between SE ratio is
  1.50, and there are no warnings (`B2/spec_a_car_identifiability.csv` → `gate`, `rho_car_lag`,
  `max_se_ratio_vs_fp_between`, `n_warnings`).
- Slopes and SE: `B2/spec_a_car_identifiability_coefs.csv` → `estimate`, `se`. z and p_raw (Wald, normal):
  `RS/D_spatial_lag_slopes.csv` → `z`, `p_raw`.
- Lag-model permutation (1,000; lag recomputed for each shuffle): `B2/permutation_bootstrap_FP_between_CAR_vs_CAR_spec_a.csv`
  → `obs_car_spec_a`, `null_q025`, `null_q975`, `p_empirical`.

| Phase | Local FP_between slope (SE), p_raw | Lag slope (SE), p_raw | Local slope: null 95% interval | Permutation p | Local slope inside null? |
|---|---|---|---|---|---|
| 1985–1991 | +0.0108 (0.0155), 0.488 | −0.0201 (0.0230), 0.383 | [−0.0198, +0.0204] | 0.307 | yes |
| 1992–2001 | −0.0012 (0.0147), 0.935 | −0.0365 (0.0221), 0.099 | [−0.0181, +0.0186] | 0.899 | yes |
| 2002–2007 | +0.0021 (0.0155), 0.895 | −0.0101 (0.0228), 0.658 | [−0.0177, +0.0172] | 0.818 | yes |
| 2008–2015 | +0.0032 (0.0151), 0.833 | +0.0445 (0.0220), 0.043 | [−0.0195, +0.0191] | 0.746 | yes |

Once the neighbours' fishing pressure is in the model, all four local FP_between slopes are near zero and inside their
permutation null. The 2008–15 H2 signal moves to the lag term (+0.0445, raw p 0.043; not Bonferroni-significant,
4 × 0.043 = 0.17). In other words, the H2 association in 2008–15 is with fishing pressure in the surrounding area,
not with the rectangle's own fishing pressure as distinct from its neighbours'.

For comparison, the CAR-alone values (observed slope / outside null?) are taken from the B2 CAR permutation above,
not from the `obs_car_alone` / `confounded_car_alone` columns of `..._CAR_vs_CAR_spec_a.csv`. Those columns are
hard-coded old values (code note 5).

---

## E. Figures

Figure numbers follow the manuscript. Scripts are in `pipeline/figures/` (shared style and inputs in
`pipeline/figures/R/`); images go to `figures/`. Every line, band and slope in Figures 2, 3, S2 and S3 comes from the
CAR models (section C and `RS/G_*`); points and lines both use |ln B_obs − ln B_pred|, on the 8,938 H2/H3 hauls.

| Figure | Script | Content and plotted statistics |
|---|---|---|
| 1 | `fig1_eeos_biomass_predictions.R` (reads `B2/haul_eeos_predictions.rds`) | H1 scatter. Titles: EEoS 1:1 R² 0.56, r² 0.98, bias −0.77; metabolism alone 0.40, 0.95, +0.92 |
| 2 | `fig2_spatial.R` | (A) map of FP_between, (B) map of haul-weighted mean \|residual\| (158 rectangles), (C) rectangle mean \|residual\| vs FP_between with the pooled CAR line; title: CAR slope +0.0036, p 0.744 |
| 3 | `fig3_temporal.R` | (A) rectangle-year mean \|residual\| by year (4,614 rectangle-years), filled by basin fishing pressure (mean ln(hours + 1) over the 158 rectangles: 9.51 in 1991 to 7.86 in 2012; `RS/G_hours_by_year.csv` → `basin_fp`), (B) % change from the 1985–2015 mean of the annual haul-weighted mean \|residual\| (mean 0.761; −12.4% in 1986 to +17.5% in 2001) and of the typical-rectangle fishing hours, exp(`basin_fp`) − 1 (mean 8,145 h; +66.1% in 1991 to −68.1% in 2012); bands labelled with the FP_within slopes and p_bonf: +0.029 (0.004), −0.027 (0.051), +0.026 (0.052), −0.023 (0.011); 1985–1991 and 2008–2015 tinted |
| S1 | `figS1_measured_vs_modelled.R` (reads `B2/h1_measured_weight_check/per_haul.csv`) | Weighed catch vs modelled B_obs |
| S2 | `figS2_h2_by_phase.R` | Rectangle × phase mean \|residual\| vs FP_between, phase CAR lines; 2008–2015 panel tinted |
| S3 | `figS3_h3_by_phase.R` | Rectangle-year mean \|residual\| vs FP_within, phase CAR lines; 1985–1991 and 2008–2015 panels tinted |

S2 and S3 replace `run_h2_presentation_car_scatter_by_phase.R` and `run_h3_presentation_re_scatter_by_phase.R`
(local scripts, never tracked in git), which plotted the signed residual against the CAR fit of the absolute residual. The gap-change figures
written by the reporting script (`B2/figures/phase_v2_presentation_H2/H3_gap_change_by_phase.png`) run on B2, but see
code note 2 below.

---

## F. Sensitivity analyses

**FP_between weighting (Table S6;** `outputs/fp_weighting_sensitivity/`**).** Year-weighted FP_between (each survey
year once) vs the primary haul-weighted mean, over the 158 rectangles: Pearson r 0.9957 (Spearman 0.9954); largest
difference +0.448 (38F8; SD of FP_between 1.153); median absolute difference 0.066 (`summary_correlations.csv`).
Shared CAR refit (`car_slopes_hw_vs_yw.csv`, p_bonf = 4 × p_raw):

| Term | Phase | Haul-weighted (primary): slope, p_bonf | Year-weighted: slope, p_bonf | Bonferroni change |
|---|---|---|---|---|
| FP_between (H2) | 1985–1991 | +0.0008, 1 | −0.0006, 1 | no |
| FP_between (H2) | 1992–2001 | −0.0226, 0.200 | −0.0230, 0.190 | no |
| FP_between (H2) | 2002–2007 | −0.0016, 1 | −0.0042, 1 | no |
| FP_between (H2) | 2008–2015 | +0.0359, 0.0081 | +0.0364, 0.0077 | no |
| FP_within (H3) | 1985–1991 | +0.0287, 0.0037 | +0.0279, 0.0039 | no |
| FP_within (H3) | 1992–2001 | −0.0267, 0.051 | −0.0296, 0.026 | **becomes significant** |
| FP_within (H3) | 2002–2007 | +0.0262, 0.052 | +0.0295, 0.025 | **becomes significant** |
| FP_within (H3) | 2008–2015 | −0.0227, 0.011 | −0.0245, 0.0066 | no |

ρ 0.1310 in both fits; REML log-likelihood −619.5 (year-weighted) vs −621.1 (`car_fit_yw.csv`).

**Length–weight table (**`outputs/lw_lookup_sensitivity/`**).** Previous lookup (v2) vs FishBase 26.06 (v3), same
10,399 H1 and 8,938 H2/H3 hauls: 1:1 log R² 0.5655 vs 0.5630 (`h1_metrics.csv`). B_pred v3/v2 median 0.999, 5th–95th
percentile 0.974–1.056; 93.9% of hauls within ±5% (`bpred_ratio.csv` → `share_within_5pct`). No Bonferroni-significant
slope moves by more than 18%; H3 1992–2001 crosses the threshold (p_bonf 0.048 → 0.051) with an unchanged slope
(`car_slopes.csv` → `flag_sig`).

---

## Code and documentation notes found while compiling (not changed)

1. **ρ is at the boundary.** ρ is 0.1310 against an upper bound of 0.1317 (the inverse of the largest eigenvalue of
   W). This is probably also true of earlier runs and should be checked there. The spatial dependence is as strong as
   the CAR parametrisation allows, so the rectangle effect is close to an intrinsic CAR.
2. **Gap-change figure significance flag.** In `run_h2h3_phase_v2_reporting.R` (around l.583), `significant` is
   `(pct_gap_lo > 0) | (pct_gap_hi < 0)`. The stored IQR-gap intervals come out reversed (lo > hi, e.g.
   `[7.81, -8.73]`), so every phase is labelled and coloured "significant", including FP_between 1985–1991 with
   p = 0.95 (`B2/phase_v2_reporting_run_log.md`, "Figures").
3. **Wrong reference-phase label.** `B2/phase_v2_car_fixed_effects.csv` → `hypothesis` / `term_plain` names the
   reference phase as "1985-1988" (the original phases); the phase_v2 reference is 1985–1991. The numbers are right;
   only the label is wrong.
4. **Stale log text.** `phase_v2_reporting_run_log.md` still prints "RE retained as companion".
5. **Hard-coded CAR-alone comparison.** In `pipeline/permutation_bootstrap_FP_between_CAR_spec_a.R` (l.386–396),
   `obs_car_alone` and `confounded_car_alone` are hard-coded (−0.0628, −0.0244, +0.0841, +0.0133; Yes/Yes/Yes/No), a
   holdover from the original-phase run (they were already present at `ccf307b`). On B2 they are wrong: the B2
   CAR-alone slopes are +0.0008, −0.0226, −0.0016, +0.0359, and only 1992–2001 and 2008–15 fall outside the null.
   The same values feed the comparison table in `B2/permutation_bootstrap_FP_between_CAR_spec_a_summary.md`. The
   CAR+lag slopes and their null are computed live and are correct. The script already defines
   `path_car_alone_summary` (l.53) but doesn't use it.
6. **Subsampling "sign + sig" definition.** `pct_sign_and_sig_match` in `run_h2h3_rectangle_subsampling_car_refit.R`
   (l.328, 340) counts same sign and the same significance status as the full sample. For a phase that is not
   significant in the full sample, that means same sign *and p ≥ 0.05*. The brief's definition (same sign and
   p < 0.05) is computed separately in `RS/D_subsampling_sign_p05.csv`.
7. **ρ boundary, two ways of expressing it.** `B2/spec_a_car_identifiability.csv` → `frac_upper_primary` = 0.998 is
   (ρ − lower)/(upper − lower). The 99.5% in section C is ρ/upper. Both put ρ at the upper bound.
