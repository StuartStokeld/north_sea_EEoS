# phase_v2 reporting — slopes / CAR / proportional effects / figures — run log

Builds the reporting stack for the policy-anchored primary model (`phase_v2`: 1985–1991 / 1992–2001 / 2002–2007 / 2008–2015). Does not overwrite original-phase `h2h3_wb_*` artifacts.

## Session
sessionInfo: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/phase_v2_reporting_sessionInfo.txt
glmmTMB 1.1.14; spaMM available = TRUE (4.6.65)

## Inputs
Loaded /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/primary_model_v2.rds: 8665 hauls, 158 rectangles; formula: abs_residual ~ FP_between * phase_v2 + FP_within * phase_v2 +      (1 | stat_rec)
phase_v2 levels: 1985-1991 | 1992-2001 | 2002-2007 | 2008-2015

## Primary (RE) fixed effects and phase-specific slopes
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/phase_v2_primary_fixed_effects.csv

## CAR sensitivity (phase_v2)
Fitting CAR: abs_residual ~ FP_between * phase_v2 + FP_within * phase_v2 + adjacency(1 | stat_rec)
CAR fit time: 0.33 sec.
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/phase_v2_car_fixed_effects.csv

### Pooled FP_between CAR contrast (H2 figure overlay)
Fitting: abs_residual ~ FP_between + FP_within * phase_v2 + adjacency(1 | stat_rec)
Pooled CAR fit time: 0.21 sec.
Pooled FP_between = -0.006909 (SE 0.010687; 95% CI [-0.027855, +0.014038]; p = 0.518)
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/phase_v2_pooled_between_coef.csv

## Phase-specific slopes
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/phase_v2_fp_slopes_by_phase.csv
### wb_car_v2
  - [H2_spatial_between] FP_between / 1985-1991: slope=-0.0046 SE=0.0121 CI=[-0.0284, +0.0191] p=0.701
  - [H2_spatial_between] FP_between / 1992-2001: slope=-0.0265 SE=0.0113 CI=[-0.0487, -0.0042] p=0.0197
  - [H2_spatial_between] FP_between / 2002-2007: slope=-0.0177 SE=0.0118 CI=[-0.0407, +0.0054] p=0.133
  - [H2_spatial_between] FP_between / 2008-2015: slope=+0.0194 SE=0.0114 CI=[-0.0030, +0.0419] p=0.089
  - [H3_temporal_within] FP_within / 1985-1991: slope=+0.0094 SE=0.0093 CI=[-0.0089, +0.0277] p=0.315
  - [H3_temporal_within] FP_within / 1992-2001: slope=-0.0373 SE=0.0108 CI=[-0.0586, -0.0161] p=0.000577
  - [H3_temporal_within] FP_within / 2002-2007: slope=+0.0273 SE=0.0109 CI=[+0.0060, +0.0487] p=0.0122
  - [H3_temporal_within] FP_within / 2008-2015: slope=-0.0310 SE=0.0078 CI=[-0.0464, -0.0156] p=7.76e-05
### wb_primary_v2
  - [H2_spatial_between] FP_between / 1985-1991: slope=-0.0167 SE=0.0112 CI=[-0.0386, +0.0052] p=0.136
  - [H2_spatial_between] FP_between / 1992-2001: slope=-0.0390 SE=0.0103 CI=[-0.0592, -0.0189] p=0.000148
  - [H2_spatial_between] FP_between / 2002-2007: slope=-0.0304 SE=0.0108 CI=[-0.0515, -0.0093] p=0.00477
  - [H2_spatial_between] FP_between / 2008-2015: slope=+0.0064 SE=0.0104 CI=[-0.0140, +0.0268] p=0.538
  - [H3_temporal_within] FP_within / 1985-1991: slope=+0.0103 SE=0.0093 CI=[-0.0080, +0.0286] p=0.269
  - [H3_temporal_within] FP_within / 1992-2001: slope=-0.0349 SE=0.0109 CI=[-0.0562, -0.0136] p=0.00131
  - [H3_temporal_within] FP_within / 2002-2007: slope=+0.0259 SE=0.0109 CI=[+0.0046, +0.0473] p=0.0175
  - [H3_temporal_within] FP_within / 2008-2015: slope=-0.0319 SE=0.0079 CI=[-0.0473, -0.0165] p=4.83e-05

## Proportional effect sizes
H2 source: `wb_car_v2` FP_between phase slopes.
H3 source: `wb_car_v2` FP_within phase slopes.
Max |CAR − RE| FP_within phase slope = 0.00242 (RE retained as companion).
Baselines (phase_v2 median residual → ratio):
  - 1985-1991: median residual=0.6401; ratio=1.8966 (189.7%); IQR(FP_within)=0.948
  - 1992-2001: median residual=0.7253; ratio=2.0654 (206.5%); IQR(FP_within)=0.480
  - 2002-2007: median residual=0.6791; ratio=1.9722 (197.2%); IQR(FP_within)=0.778
  - 2008-2015: median residual=0.6493; ratio=1.9142 (191.4%); IQR(FP_within)=0.897
H2 IQR(FP_between) across 158 rectangles = 1.8156.
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/phase_v2_proportional_effects_H2.csv
  H2 1985-1991: slope=-0.0046; IQR gap closed by 1.78% [10.62, -7.46]
  H2 1992-2001: slope=-0.0265; IQR gap closed by 9.09% [16.40, 1.48]
  H2 2002-2007: slope=-0.0177; IQR gap closed by 6.41% [14.46, -1.99]
  H2 2008-2015: slope=+0.0194; IQR gap widened by 7.52% [1.12, -16.53]
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/phase_v2_proportional_effects_H3.csv
  H3 1985-1991: slope=+0.0094; IQR gap widened by 1.89% [1.78, -5.62]
  H3 1992-2001: slope=-0.0373; IQR gap closed by 3.44% [5.37, 1.49]
  H3 2002-2007: slope=+0.0273; IQR gap widened by 4.35% [-0.94, -7.82]
  H3 2008-2015: slope=-0.0310; IQR gap closed by 5.74% [8.53, 2.91]

## Figures
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/figures/phase_v2_wb_gap_change_by_phase.png
H2 pooled overlay (IQR scale): +2.542% [10.058%, -5.265%]
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/figures/phase_v2_presentation_H2_gap_change_by_phase.png
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/figures/phase_v2_presentation_H3_gap_change_by_phase.png
  H2 fig 1985-1991: gap +1.78% [10.62, -7.46]; significant
  H2 fig 1992-2001: gap +9.09% [16.40, +1.48]; significant
  H2 fig 2002-2007: gap +6.41% [14.46, -1.99]; significant
  H2 fig 2008-2015: gap -7.52% [1.12, -16.53]; significant
  H3 fig 1985-1991: gap -1.89% [1.78, -5.62]; significant
  H3 fig 1992-2001: gap +3.44% [5.37, +1.49]; significant
  H3 fig 2002-2007: gap -4.35% [-0.94, -7.82]; significant
  H3 fig 2008-2015: gap +5.74% [8.53, +2.91]; significant
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/phase_v2_reporting_model_objects.rds
Updated /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/primary_model_v2.rds with CAR / pooled fits.

## Outputs
- /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/phase_v2_fp_slopes_by_phase.csv
- /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/phase_v2_primary_fixed_effects.csv
- /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/phase_v2_car_fixed_effects.csv
- /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/phase_v2_proportional_effects_H2.csv
- /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/phase_v2_proportional_effects_H3.csv
- /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/phase_v2_pooled_between_coef.csv
- /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/phase_v2_reporting_model_objects.rds
- /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/figures/phase_v2_wb_gap_change_by_phase.png
- /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/figures/phase_v2_presentation_H2_gap_change_by_phase.png
- /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/figures/phase_v2_presentation_H3_gap_change_by_phase.png
- /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/phase_v2_reporting_sessionInfo.txt
- /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/phase_v2_reporting_run_log.md (this file)

display_discussion drafts not rewritten by this script — use these phase_v2_* artifacts when updating One page / H2 / H3 drafts.

Supplementary CAR diagnostics (leave-one-rectangle-out, CAR R², signed vs unsigned residual audit) are a separate step that reads this fit_car and does not refit the signed primary model: Rscript --vanilla pipeline/run_h2h3_car_reporting_diagnostics.R
