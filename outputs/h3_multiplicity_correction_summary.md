# H3 multiplicity correction — four phase-specific contrasts

Source model: `wb_car_v2` (`FP_within` × `phase_v2` slopes). Family size m = 4; α = 0.05; Bonferroni α_adj = 0.05/4 = 0.0125. H2 is corrected separately as its own m = 4 family (`h2_multiplicity_correction_summary.md`); not pooled with H3. Separate families reflect distinct spatial vs temporal disturbance pathways, not a data-driven split.

## Results table

| phase | slope | SE | gap change (IQR) | raw p | Bonferroni p | sig α=0.05 | sig α_adj=0.0125 |
|---|---|---|---|---|---|---|---|
| 1985-1991 | +0.0287 | 0.0087 | widened 5.43% | 0.0009 | 0.0037 | Y | Y |
| 1992-2001 | -0.0267 | 0.0107 | closed 2.24% | 0.0127 | 0.0508 | Y | N |
| 2002-2007 | +0.0262 | 0.0106 | widened 3.99% | 0.0131 | 0.0523 | Y | N |
| 2008-2015 | -0.0227 | 0.0076 | closed 3.98% | 0.0028 | 0.0112 | Y | Y |

## Interpretation

Family of four phase-specific H3 (`FP_within`) contrasts from `wb_car_v2` (α = 0.05; Bonferroni α_adj = 0.0125). Uncorrected significant phases: 1985-1991, 1992-2001, 2002-2007, 2008-2015. After Bonferroni: 1985-1991, 2008-2015. H2 is corrected separately (see `h2_multiplicity_correction_summary.md`); H2 and H3 are FWER-corrected as separate families because they test distinct, independently motivated disturbance pathways (spatial vs temporal fishing pressure), not because of any data-driven reason to keep them apart.

### Notes

- Bonferroni-adjusted p = min(1, p_raw × 4).
- Significance under α_adj = 0.0125 is equivalent to Bonferroni p < 0.05.
- H2 and H3 are corrected as **separate** m = 4 families (spatial vs temporal disturbance pathways); not pooled to m = 8.
- Additive check only; does not replace spatial-null / permutation / KNN work.

