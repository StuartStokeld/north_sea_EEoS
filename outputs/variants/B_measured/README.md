# Sensitivity: measured catch weight as B_obs (B_measured) vs B2 on the same hauls

Script: `audit/scripts/measured_bobs_sensitivity.R`. This covers H1 and the primary CAR model only, with no
robustness runs. No pipeline code was changed. B_pred, S, N and E are B2's. Only B_obs changes.

**How B_obs_measured is built:**
- Source: the 9 Nov 2026 HL CSV. `SpeciesCategoryWeight` is this export's name for CatCatchWgt, and
  `SpeciesCategory` its name for CatIdentifier (the export has no `CatIdentifier` column).
- Hauls and taxa: the B2 H1 hauls, using each haul's S/N/E taxa only (the taxa present in the cleaned, effort-aligned
  HL bins).
- One weight per haul × taxon × category. DataType C weights are multiplied by HaulDur/60.
- Complete hauls only: every category of every S/N/E taxon must have a weight > 0. Weights that are NA, −9, −900 or 0
  count as missing.
- If the sex rows of one category carry different weights, the category is treated as invalid and the haul is
  dropped (see the note below).

**H2/H3 sample:** rebuilt with the live panel functions, with the ≥ 10 hauls per rectangle rule re-applied. A guard in
the script checks that this rebuild reproduces B2 exactly (8,938 hauls, 158 rectangles, the same slopes).

## Units

**Flagged blocks** (median measured/in-house < 0.05; excluded from the main run). Source: `units_flagged_blocks.csv`.

| Country | Years | Complete hauls | Median ratio |
|---|---|---|---|
| DE | 1990–2003 | 370 | 0.0099 |
| DK | 1985–1999 | 171 | 0.0096 |
| GB | 1985–1990, 2001–2002 | 63 | 0.0093 |
| NO | 1989–1996, 1998–2002 | 364 | 0.0099 |
| SE | 1985–1990, 1993–2001 | 273 | 0.0093 |
| **Total** | 65 country-years | **1,241** | |

**Not flagged but wrong by ×10:** NO 2010, 2011, 2014 and 2015 (90 complete hauls) have a median ratio of about 0.095.
This is the documented Norwegian "one tenth" error (ICES 2023, A7.1). The < 0.05 threshold does not catch these
blocks, so they are **in the main run**. A supplementary run excludes them.

## Results

| | B2, all hauls | B2 in-house, same hauls | **Measured (main run)** | B2 in-house, same hauls excl. ×10 | Measured excl. ×10 (supplementary) |
|---|---|---|---|---|---|
| H1 hauls (% of B2) | 10,399 | 3,138 (30.2%) | 3,138 (30.2%) | 3,048 (29.3%) | 3,048 (29.3%) |
| H1 rectangles | 194 | 184 | 184 | | |
| H2/H3 hauls / rectangles | 8,938 / 158 | 2,145 / 109 (24.0%) | 2,145 / 109 | 1,984 / 100 | 1,984 / 100 |
| 1:1 log R² | 0.563 | 0.538 | 0.388 | 0.537 | 0.487 |
| Pearson r² | 0.982 | 0.979 | 0.882 | 0.979 | 0.963 |
| Mean log bias | −0.768 | −0.762 | −0.850 | −0.767 | −0.788 |
| Median B_pred/B_obs | 2.15 | 2.12 | 2.19 | 2.12 | 2.17 |
| Measured/in-house: median [5–95%] | | | 0.980 [0.816, 1.114] | | 0.982 [0.853, 1.12] |

The measured/in-house ratio over all complete hauls, including the flagged blocks, is 0.936 [0.009, 1.097]. Within
the flagged blocks alone it is 0.0097 [0.0085, 0.0110].

**Primary CAR slopes (|residual|), measured vs B2 on the same hauls.** Cells are slope (SE), p_bonf. "≠" marks a phase
where Bonferroni significance (p < 0.05) differs between measured and B2.

| Term | Phase | B2, same hauls | Measured (main) | | B2, same excl. ×10 | Measured excl. ×10 | |
|---|---|---|---|---|---|---|---|
| FP_between | 1985–91 | +0.010 (0.020), 1 | +0.038 (0.034), 1 | | +0.007 (0.021), 1 | +0.005 (0.023), 1 | |
| FP_between | 1992–2001 | −0.036 (0.023), 0.45 | −0.007 (0.040), 1 | | −0.027 (0.024), 1 | −0.028 (0.027), 1 | |
| FP_between | 2002–07 | −0.006 (0.017), 1 | +0.026 (0.028), 1 | | −0.002 (0.018), 1 | −0.007 (0.020), 1 | |
| FP_between | 2008–15 | +0.018 (0.015), 0.97 | **−0.111 (0.022), 2.6e−6** | **≠** | +0.013 (0.016), 1 | +0.010 (0.017), 1 | |
| FP_within | 1985–91 | **+0.054 (0.022), 0.048** | +0.052 (0.041), 0.79 | **≠** | **+0.057 (0.023), 0.045** | **+0.082 (0.026), 0.006** | |
| FP_within | 1992–2001 | −0.051 (0.044), 1 | +0.002 (0.084), 1 | | −0.044 (0.045), 1 | −0.032 (0.052), 1 | |
| FP_within | 2002–07 | +0.060 (0.025), 0.067 | +0.090 (0.047), 0.23 | | **+0.065 (0.026), 0.045** | +0.072 (0.030), 0.059 | **≠** |
| FP_within | 2008–15 | **−0.047 (0.016), 0.011** | +0.006 (0.030), 1 | **≠** | −0.038 (0.017), 0.11 | −0.026 (0.020), 0.79 | |

Sources: `car_slopes_measured_vs_b2_same_hauls.csv`, `supp_excl_x10_car_slopes.csv`, `h1_metrics.csv`,
`supp_excl_x10_h1_metrics.csv`, `ratio_measured_over_inhouse.csv`.

**Sample by country** (`sample_by_country.csv`):

| Country | B2 H1 hauls | Lost: incomplete | Lost: flagged | H1 kept (%) | B2 H2/H3 | H2/H3 kept (%) |
|---|---|---|---|---|---|---|
| DE | 2,140 | 1,605 | 370 | 165 (7.7) | 2,139 | 110 (5.1) |
| DK | 1,034 | 330 | 171 | 533 (51.5) | 1,029 | 526 (51.1) |
| FR | 1,787 | 711 | 0 | 1,076 (60.2) | 1,703 | 932 (54.7) |
| GB | 431 | 368 | 63 | 0 (0) | 431 | 0 (0) |
| GB-SCT | 895 | 849 | 0 | 46 (5.1) | 877 | 12 (1.4) |
| NL | 1,816 | 1,589 | 0 | 227 (12.5) | 1,767 | 166 (9.4) |
| NO | 974 | 210 | 364 | 400 (41.1) | 972 | 379 (39.0) |
| SE | 1,322 | 358 | 273 | 691 (52.3) | 20 | 20 (100) |
| **All** | **10,399** | **6,020** | **1,241** | **3,138 (30.2)** | **8,938** | **2,145 (24.0)** |

## Notes

1. **The main-run H2 2008–15 sign reversal is a units artefact.** In 2008–15, ln(measured/in-house) correlates with
   FP_between at r = 0.24 (`diagnostic_ratio_vs_fp_by_phase.csv`). The ×10 Norwegian hauls have low B_obs in
   low-FP_between rectangles: NO has a median ratio of 0.82 and a mean FP_between of 8.1, against 9.3–9.5 for DK and
   FR (`diagnostic_2008_2015_by_country.csv`). Excluding the four ×10 blocks removes the reversal. All eight slopes
   then match B2 in sign, and the H2 2008–15 slope is +0.010 vs +0.013.
2. **Some sex rows carry different weights, so "never sum across sex rows" doesn't hold for them.** Of 2,287
   sex-split categories, 1,370 carry different weights on their sex rows, mostly F vs M. One example is
   *Amblyraja radiata* in FR 1999 haul 24: F 1,800 g, M 4,200 g. These look like genuine sex-specific weights, which
   would be summed, rather than one sex-aggregated weight repeated on each row.
   - Under the brief's rule they are ambiguous, so the haul is dropped. That removes 894 hauls that would otherwise be
     complete.
   - Rows: `category_keys_with_multiple_weights.csv`.
3. **Incompleteness is the main loss.** 6,020 of 10,399 hauls (58%) have at least one taxon with a missing weight
   (37,925 category records ≤ 0 or −9). Coverage is very uneven by country: DE, GB, GB-SCT and NL lose 88–100% of
   their hauls. The H2/H3 sample keeps 24% of hauls and 109 of 158 rectangles. The matched comparison is therefore
   dominated by FR, DK, NO and SE.
4. **Even on matched hauls, B2's own Bonferroni results change on this subset.** H3 2002–07 crosses 0.05 between the
   two matched sets: 0.067 with the ×10 blocks, 0.045 without. That is the reduced sample, not the B_obs definition.
