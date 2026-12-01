# H2 multiplicity correction — four phase-specific contrasts

Source model: `wb_car_v2` (`FP_between` × `phase_v2` slopes). Family size m = 4; α = 0.05; Bonferroni α_adj = 0.05/4 = 0.0125. H3 is corrected separately as its own m = 4 family (`h3_multiplicity_correction_summary.md`); not pooled with H2.

## Results table

| phase | slope | SE | gap change (IQR) | raw p | Bonferroni p | sig α=0.05 | sig α_adj=0.0125 |
|---|---|---|---|---|---|---|---|
| 1985-1991 | +0.0008 | 0.0121 | widened 0.28% | 0.9468 | 1.0000 | N | N |
| 1992-2001 | -0.0226 | 0.0115 | closed 7.18% | 0.0501 | 0.2003 | N | N |
| 2002-2007 | -0.0016 | 0.0119 | closed 0.55% | 0.8902 | 1.0000 | N | N |
| 2008-2015 | +0.0359 | 0.0116 | widened 13.01% | 0.0020 | 0.0081 | Y | Y |

## Interpretation

Family of four phase-specific H2 (`FP_between`) contrasts from `wb_car_v2` (α = 0.05; Bonferroni α_adj = 0.0125). Uncorrected significant phases: 2008-2015. After Bonferroni: 2008-2015. H3 is corrected separately (see `h3_multiplicity_correction_summary.md`); H2 and H3 are not pooled into a joint m = 8 family.

### Notes

- Bonferroni-adjusted p = min(1, p_raw × 4).
- Significance under α_adj = 0.0125 is equivalent to Bonferroni p < 0.05.
- H2 and H3 are corrected as **separate** m = 4 families (spatial vs temporal disturbance pathways); not pooled to m = 8.
- Additive check only; does not replace spatial-null / permutation / KNN work.

