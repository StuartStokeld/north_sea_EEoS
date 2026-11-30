# Audit fix comparison: current vs Branch A

Branch `fix/audit-code-bugs` (Branch A), 13 Nov 2026. Columns:

- **current:** `fix/haul-effort-datatype` outputs before the audit fixes (exactly 30-min hauls; snapshot taken
  12 Nov 2026).
- **A:** after the GATE B code fixes, with the full live pipeline re-run (all scripts exit 0).

Branch A fixes:

- **F-A5:** H2/H3 response `abs_residual` = |ln B_obs − ln B_pred|.
- **F-A1/A2:** ICES LngtCode midpoints ("0" +2.5 mm; "5" +2.5 cm).
- **F-A16:** EEoS solves with max |constraint deviation| > 5% are excluded.
- **F-B13/B15:** the CAR adjacency, blended model and spatial lag are built in live scripts.
- **F-B12:** *Ostrea edulis* and *Todarodes* added to the non-fish list.

Tables are built by `audit/scripts/fix_comparison.R`; the numbers are in `audit_fix_comparison_tables_h1.csv` and
`audit_fix_comparison_tables_car.csv`.

## Counts and H1

| | current | A |
|---|---|---|
| H1 hauls | 10,128 | 10,123 |
| H2/H3 hauls | 8,670 | 8,665 |
| H2/H3 rectangles | 158 | 158 |
| 1:1 log R² | 0.6610 | 0.6551 |
| Pearson r (ln B_obs, ln B_pred) | 0.9855 | 0.9865 |
| Mean log bias (ln B_obs − ln B_pred) | −0.652 | −0.663 |
| Bias-removed R² | 0.9282 | 0.9334 |
| Median B_pred / B_obs | 1.958 | 1.968 |
| H2/H3 response | `residual` (signed) | `abs_residual` |

## Primary CAR model: phase-specific slopes

Model: `<response> ~ FP_between * phase_v2 + FP_within * phase_v2 + adjacency(1 | stat_rec)`, REML.

Each cell is slope (SE) and Bonferroni p (×4 within each hypothesis family). `*` raw p < 0.05; `**` Bonferroni
p < 0.05.

| Term | Phase | current (signed) | A (absolute) |
|---|---|---|---|
| H2 FP_between | 1985–1991 | +0.0042 (0.0136), p_bonf 1 | −0.0046 (0.0121), p_bonf 1 |
| H2 FP_between | 1992–2001 | +0.0257 (0.0128), p_bonf 0.18 * | −0.0265 (0.0113), p_bonf 0.079 * |
| H2 FP_between | 2002–2007 | +0.0129 (0.0132), p_bonf 1 | −0.0177 (0.0118), p_bonf 0.53 |
| H2 FP_between | 2008–2015 | −0.0255 (0.0129), p_bonf 0.19 * | +0.0194 (0.0114), p_bonf 0.36 |
| H3 FP_within | 1985–1991 | −0.0114 (0.0106), p_bonf 1 | +0.0094 (0.0093), p_bonf 1 |
| H3 FP_within | 1992–2001 | +0.0343 (0.0123), p_bonf 0.021 ** | −0.0373 (0.0108), p_bonf 0.0023 ** |
| H3 FP_within | 2002–2007 | −0.0316 (0.0124), p_bonf 0.043 ** | +0.0273 (0.0109), p_bonf 0.049 ** |
| H3 FP_within | 2008–2015 | +0.0321 (0.0089), p_bonf 0.0012 ** | −0.0310 (0.0078), p_bonf 0.00031 ** |

The signs are not comparable across columns. With the signed residual, a positive slope means B_obs rises relative to
B_pred, which narrows the (mostly negative) gap. With the absolute residual, a positive slope means the size of the
EEoS failure grows. 96.7% of residuals are negative, so absolute slopes are roughly the signed slopes negated.

## Which fix drove which change

The audit's single-fix refits (`audit/outputs/lngtcode/`) separate the effects.

- **H1 metrics: the length-code midpoints.** The midpoints alone take log R² from 0.6610 to 0.6565, the mean bias
  from −0.652 to −0.664, the bias-removed R² from 0.928 to 0.933 and the median ratio from 1.958 to 1.968.
  Excluding the five failed solves accounts for the rest (log R² 0.6565 → 0.6551) and removes the same five hauls
  from H2/H3 (8,670 → 8,665).
- **CAR slopes: the absolute residual.** Switching response flips every sign and is the only change that alters the
  pattern.
- **H2 1992–2001.** On the absolute residual alone this slope is Bonferroni-significant (−0.0297, p_bonf 0.032). The
  midpoints weaken it to −0.0256 (p_bonf 0.098), and excluding the failed solves leaves −0.0265 (p_bonf 0.079): raw
  significant only. No H2 slope is Bonferroni-significant in A.
- **H3.** 1992–2001 and 2008–2015 are robust to every fix. 2002–2007 is borderline: p_bonf 0.064 on the absolute
  residual alone, 0.053 with the midpoints, and 0.049 in A once the five failed solves are excluded. Its Bonferroni
  significance therefore depends on five hauls and shouldn't be read as firm.
- **No effect on these tables:**
  - The live adjacency matrix is cell-identical to the old one.
  - The blended-model and dropped archive cross-checks don't feed the primary model.
  - The non-fish additions change nothing yet, because those taxa had no LW coefficients and were already dropped.
  - The recomputed spatial lag (F-B15) only affects the Spec A robustness model (`outputs/spec_a_car_identifiability.md`).
