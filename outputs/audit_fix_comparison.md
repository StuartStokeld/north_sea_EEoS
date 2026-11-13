# Audit fix comparison: current, A, B2-v2, B2

Columns:

- **current:** `fix/haul-effort-datatype` before the audit fixes (signed residual; snapshot of 12 Nov 2026).
- **A:** `fix/audit-code-bugs`. Absolute residual (F-A5), ICES LngtCode midpoints (F-A1/A2), failed EEoS solves
  excluded (F-A16), live spatial inputs (F-B13/B15), non-fish list (F-B12). Full live pipeline.
- **B2-v2:** `fix/audit-data-definitions`, in-house B_obs, **v2** (May 2026) lookup. 9 Nov 2026 HL and HH; all
  effort-kept hauls (no FishGlob match required). H1 + primary model only (`outputs/variants/B2_v2/`).
- **B2:** as B2-v2 with the **v3** lookup (FishBase 26.06; the new primary). H1 + primary model only
  (`outputs/variants/B2/`).

In-house B_obs = Σ raw count × a·L^b over the same length bins, species pool, midpoints, DataType conversion and
LW table as E. stat_rec comes from HH. B1 (FishGlob B_obs with NA weights filled) was not run; see "Lookup and DATRAS
updates" below.

Built by `audit/scripts/fix_comparison.R`; numbers in `audit_fix_comparison_tables_h1.csv` and `_car.csv`.

## Counts and H1

| | current | A | B2-v2 | B2 |
|---|---|---|---|---|
| H1 hauls | 10,128 | 10,123 | 10,399 | 10,399 |
| H2/H3 hauls | 8,670 | 8,665 | 8,938 | 8,938 |
| H2/H3 rectangles | 158 | 158 | 158 | 158 |
| 1:1 log R² | 0.6610 | 0.6551 | 0.5655 | 0.5630 |
| Pearson r (ln B_obs, ln B_pred) | 0.9855 | 0.9865 | 0.9915 | 0.9910 |
| Mean log bias (ln B_obs − ln B_pred) | −0.652 | −0.663 | −0.768 | −0.768 |
| Bias-removed R² | 0.9282 | 0.9334 | 0.9422 | 0.9410 |
| Median B_pred / B_obs | 1.958 | 1.968 | 2.153 | 2.154 |
| H2/H3 response | `residual` | `abs_residual` | `abs_residual` | `abs_residual` |
| B_obs | FishGlob | FishGlob | in-house | in-house |
| LW lookup | v2 | v2 | v2 | v3 |

**Lookup only (diagnostic, FishGlob B_obs held fixed, 10,165 hauls):** 1:1 log R² v2 0.6544 vs v3 0.6514. B_pred
v3/v2 median 0.999, 5th–95th percentile 0.974–1.057, 93.8% of hauls within ±5% (`audit/outputs/branch_b/lookup_diagnostic.md`).

## Primary CAR model: phase-specific slopes

Model: `<response> ~ FP_between * phase_v2 + FP_within * phase_v2 + adjacency(1 | stat_rec)`, REML.

Each cell is slope (SE) and Bonferroni p (×4 per family). `*` raw p < 0.05; `**` Bonferroni p < 0.05. Signs in
"current" (signed residual) are not comparable with the other columns (absolute residual).

| Term | Phase | current | A | B2-v2 | B2 |
|---|---|---|---|---|---|
| H2 FP_between | 1985–1991 | +0.0042 (0.0136), p_bonf 1 | −0.0046 (0.0121), p_bonf 1 | +0.0029 (0.0120), p_bonf 1 | +0.0008 (0.0121), p_bonf 1 |
| H2 FP_between | 1992–2001 | +0.0257 (0.0128), p_bonf 0.18 * | −0.0265 (0.0113), p_bonf 0.079 * | −0.0209 (0.0115), p_bonf 0.27 | −0.0226 (0.0115), p_bonf 0.20 |
| H2 FP_between | 2002–2007 | +0.0129 (0.0132), p_bonf 1 | −0.0177 (0.0118), p_bonf 0.53 | −0.0025 (0.0119), p_bonf 1 | −0.0016 (0.0119), p_bonf 1 |
| H2 FP_between | 2008–2015 | −0.0255 (0.0129), p_bonf 0.19 * | +0.0194 (0.0114), p_bonf 0.36 | +0.0336 (0.0115), p_bonf 0.015 ** | +0.0359 (0.0116), p_bonf 0.0081 ** |
| H3 FP_within | 1985–1991 | −0.0114 (0.0106), p_bonf 1 | +0.0094 (0.0093), p_bonf 1 | +0.0244 (0.0086), p_bonf 0.018 ** | +0.0287 (0.0087), p_bonf 0.0037 ** |
| H3 FP_within | 1992–2001 | +0.0343 (0.0123), p_bonf 0.021 ** | −0.0373 (0.0108), p_bonf 0.0023 ** | −0.0266 (0.0106), p_bonf 0.048 ** | −0.0267 (0.0107), p_bonf 0.051 * |
| H3 FP_within | 2002–2007 | −0.0316 (0.0124), p_bonf 0.043 ** | +0.0273 (0.0109), p_bonf 0.049 ** | +0.0228 (0.0104), p_bonf 0.12 * | +0.0262 (0.0106), p_bonf 0.052 * |
| H3 FP_within | 2008–2015 | +0.0321 (0.0089), p_bonf 0.0012 ** | −0.0310 (0.0078), p_bonf 0.00031 ** | −0.0261 (0.0075), p_bonf 0.0021 ** | −0.0227 (0.0076), p_bonf 0.011 ** |

## What drove what

**current → A (code fixes).** The H1 changes come from the length-code midpoints, plus the five failed solves
excluded. The switch to the absolute residual flips every slope sign; it is the only fix that changes the pattern.
Single-fix refits (`audit/outputs/lngtcode/`) show:

- H2 1992–2001: Bonferroni-significant on the absolute residual alone (p_bonf 0.032), then 0.098 with the midpoints,
  then 0.079 in A.
- H3 2002–2007: crosses 0.05 only once the five failed solves are excluded (0.064 → 0.053 → 0.049).

The adjacency rebuild (cell-identical to the old matrix), the non-fish list and the recomputed lag don't affect the
primary model.

**A → B2-v2 (B_obs definition).** This is the large change. B2-v2 differs from A in three ways:

1. B_obs is in-house rather than FishGlob.
2. The haul set adds 276 hauls: 234 with no FishGlob record (232 French, 2 Swedish) and 42 that FishGlob has but A
   excluded for zero or missing FishGlob B_obs.
3. The 9 Nov HL replaces the April HL (51 GB-SCT 2014–15 hauls differ; negligible).

In-house B_obs is a median 0.91 of FishGlob's (5th–95th percentile 0.77–1.02; `audit/outputs/branch_b/b2_report.md`
(d)). B_pred is unchanged, so the bias grows (−0.663 → −0.768) and the 1:1 log R² falls from 0.655 to 0.566. The
association improves (Pearson r 0.9865 → 0.9915; bias-removed R² 0.933 → 0.942).

The new haul set isn't what changes H1. On the FishGlob-matched hauls alone, B2 gives log R² 0.558, against 0.563 on
all hauls.

The slopes change materially:

- H2 2008–2015 becomes Bonferroni-significant (+0.034, p_bonf 0.015).
- H2 1992–2001 loses raw significance.
- H3 1985–1991 becomes Bonferroni-significant (+0.024, p_bonf 0.018).
- H3 2002–2007 drops to raw-only significance.
- H3 1992–2001 and 2008–2015 keep their signs. 2008–2015 stays clearly significant; 1992–2001 sits at the Bonferroni
  boundary.

The B_obs definition is therefore the step the H2/H3 conclusions are most sensitive to. Separating its effect from
the 276 added hauls would need one more refit (B2 restricted to the FishGlob-matched hauls).

**B2-v2 → B2 (lookup only).** The v3 lookup changes E and m_min substantially in a minority of hauls. The share
affected rises from 18% (1985–91) to 40% (2008–15), mostly through newly resolved small species becoming the m_min
species. But B_pred moves little: 94% of hauls within ±5%.

In the diagnostic, ln(B_pred v3/v2) correlates with FP_within in 2008–2015 at r = 0.111 (Spearman 0.054). It is
weaker elsewhere (|r| ≤ 0.075; `audit/outputs/branch_b/lookup_diag_bpred_ratio_structure_by_phase.csv`).

In the fitted model the lookup moves no significant slope by more than 18%. The largest move is H3 1985–1991
(+0.0244 → +0.0287); H3 2008–2015 moves by −13%. One significance flag occurs: H3 1992–2001 crosses the Bonferroni
threshold (p_bonf 0.048 → 0.051) with an unchanged slope (−0.0266 → −0.0267). Two non-significant near-zero H2 slopes
change by more than 20% in relative terms (1985–91 and 2002–07; `audit/outputs/branch_b/lookup_effect_car_slopes.csv`).

**Lookup and DATRAS updates.** The lookup update is small in H1 (log R² 0.6544 vs 0.6514) and moves the slopes only at
the margin. The DATRAS download update affects 51 hauls. B1 (FishGlob B_obs, filled) was not run, because B2-v2 vs A
already isolates the B_obs definition up to the haul set, and the lookup effect is measured directly.

## B2 details

Source: `audit/outputs/branch_b/b2_report.md`.

- **Negative residuals:** 99.2% of H1 hauls and 99.1% of H2/H3 hauls. The absolute slopes mirror the signed ones;
  every phase has the same magnitude and opposite sign, with the same Bonferroni pattern (`b2_car_signed_vs_abs.csv`).
- **FishGlob-matched hauls:** 10,165 of the 10,172 matched hauls pass the filters and solve (5 failed solves, 2
  filtered). On them, H1 log R² is 0.558, Pearson r 0.991 and the median B_pred/B_obs 2.16.
- **F-A11 entries:** the 8 SL / untyped / other records used as TL hold 0.004% of individuals and 0.009% of B2
  biomass, across 103 hauls. One entry (*Gymnammodytes semisquamatus*, untyped, b 3.48) makes up 62% of the biomass
  of a single haul.
