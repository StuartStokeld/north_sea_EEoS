# phase_v2 reporting — slopes / CAR / proportional effects / figures — run log

Builds the reporting stack for the policy-anchored primary model (`phase_v2`: 1985–1991 / 1992–2001 / 2002–2007 / 2008–2015). Does not overwrite original-phase `h2h3_wb_*` artifacts.

## Session
sessionInfo: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/phase_v2_reporting_sessionInfo.txt
glmmTMB 1.1.14; spaMM available = TRUE (4.6.65)

## Inputs
Loaded /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/primary_model_v2.rds: 8938 hauls, 158 rectangles; formula: abs_residual ~ FP_between * phase_v2 + FP_within * phase_v2 +      (1 | stat_rec)
phase_v2 levels: 1985-1991 | 1992-2001 | 2002-2007 | 2008-2015

## Primary (RE) fixed effects and phase-specific slopes
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/phase_v2_primary_fixed_effects.csv

## CAR sensitivity (phase_v2)
Fitting CAR: abs_residual ~ FP_between * phase_v2 + FP_within * phase_v2 + adjacency(1 | stat_rec)
CAR fit time: 0.35 sec.
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/phase_v2_car_fixed_effects.csv

### Pooled FP_between CAR contrast (H2 figure overlay)
Fitting: abs_residual ~ FP_between + FP_within * phase_v2 + adjacency(1 | stat_rec)
Pooled CAR fit time: 0.20 sec.
Pooled FP_between = +0.003550 (SE 0.010857; 95% CI [-0.017729, +0.024829]; p = 0.7437)
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/phase_v2_pooled_between_coef.csv

## Phase-specific slopes
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/phase_v2_fp_slopes_by_phase.csv
### wb_car_v2
  - [H2_spatial_between] FP_between / 1985-1991: slope=+0.0008 SE=0.0121 CI=[-0.0228, +0.0244] p=0.947
  - [H2_spatial_between] FP_between / 1992-2001: slope=-0.0226 SE=0.0115 CI=[-0.0452, +0.0000] p=0.0501
  - [H2_spatial_between] FP_between / 2002-2007: slope=-0.0016 SE=0.0119 CI=[-0.0251, +0.0218] p=0.89
  - [H2_spatial_between] FP_between / 2008-2015: slope=+0.0359 SE=0.0116 CI=[+0.0131, +0.0587] p=0.00202
  - [H3_temporal_within] FP_within / 1985-1991: slope=+0.0287 SE=0.0087 CI=[+0.0117, +0.0458] p=0.000928
  - [H3_temporal_within] FP_within / 1992-2001: slope=-0.0267 SE=0.0107 CI=[-0.0477, -0.0057] p=0.0127
  - [H3_temporal_within] FP_within / 2002-2007: slope=+0.0262 SE=0.0106 CI=[+0.0055, +0.0469] p=0.0131
  - [H3_temporal_within] FP_within / 2008-2015: slope=-0.0227 SE=0.0076 CI=[-0.0376, -0.0078] p=0.00279
### wb_primary_v2
  - [H2_spatial_between] FP_between / 1985-1991: slope=-0.0154 SE=0.0110 CI=[-0.0369, +0.0062] p=0.162
  - [H2_spatial_between] FP_between / 1992-2001: slope=-0.0393 SE=0.0103 CI=[-0.0596, -0.0191] p=0.000141
  - [H2_spatial_between] FP_between / 2002-2007: slope=-0.0184 SE=0.0108 CI=[-0.0396, +0.0029] p=0.09
  - [H2_spatial_between] FP_between / 2008-2015: slope=+0.0189 SE=0.0105 CI=[-0.0016, +0.0395] p=0.0711
  - [H3_temporal_within] FP_within / 1985-1991: slope=+0.0303 SE=0.0087 CI=[+0.0132, +0.0473] p=0.000497
  - [H3_temporal_within] FP_within / 1992-2001: slope=-0.0247 SE=0.0107 CI=[-0.0457, -0.0036] p=0.0216
  - [H3_temporal_within] FP_within / 2002-2007: slope=+0.0244 SE=0.0106 CI=[+0.0036, +0.0451] p=0.0212
  - [H3_temporal_within] FP_within / 2008-2015: slope=-0.0239 SE=0.0076 CI=[-0.0388, -0.0090] p=0.00166

## Proportional effect sizes
H2 source: `wb_car_v2` FP_between phase slopes.
H3 source: `wb_car_v2` FP_within phase slopes.
Max |CAR − RE| FP_within phase slope = 0.00205 (glmmTMB random-intercept fits are intermediate steps only; not reported).
Baselines (phase_v2 median residual → ratio):
  - 1985-1991: median residual=0.7303; ratio=2.0758 (207.6%); IQR(FP_within)=0.965
  - 1992-2001: median residual=0.8159; ratio=2.2611 (226.1%); IQR(FP_within)=0.470
  - 2002-2007: median residual=0.7722; ratio=2.1645 (216.4%); IQR(FP_within)=0.811
  - 2008-2015: median residual=0.7260; ratio=2.0668 (206.7%); IQR(FP_within)=0.915
H2 IQR(FP_between) across 158 rectangles = 1.8106.
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/phase_v2_proportional_effects_H2.csv
  H2 1985-1991: slope=+0.0008; IQR gap widened by 0.28% [-8.73, 7.81]
  H2 1992-2001: slope=-0.0226; IQR gap closed by 7.18% [-0.00, 14.08]
  H2 2002-2007: slope=-0.0016; IQR gap closed by 0.55% [-7.47, 8.25]
  H2 2008-2015: slope=+0.0359; IQR gap widened by 13.01% [-21.71, -4.65]
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/phase_v2_proportional_effects_H3.csv
  H3 1985-1991: slope=+0.0287; IQR gap widened by 5.43% [-8.72, -2.20]
  H3 1992-2001: slope=-0.0267; IQR gap closed by 2.24% [0.48, 3.98]
  H3 2002-2007: slope=+0.0262; IQR gap widened by 3.99% [-7.21, -0.83]
  H3 2008-2015: slope=-0.0227; IQR gap closed by 3.98% [1.38, 6.55]

## Figures
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/figures/phase_v2_wb_gap_change_by_phase.png
H2 pooled overlay (IQR scale): -1.210% [5.925%, -8.624%]
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/figures/phase_v2_presentation_H2_gap_change_by_phase.png
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/figures/phase_v2_presentation_H3_gap_change_by_phase.png
  H2 fig 1985-1991: gap -0.28% [-8.73, +7.81]; not significant
  H2 fig 1992-2001: gap +7.18% [-0.00, +14.08]; not significant
  H2 fig 2002-2007: gap +0.55% [-7.47, +8.25]; not significant
  H2 fig 2008-2015: gap -13.01% [-21.71, -4.65]; significant
  H3 fig 1985-1991: gap -5.43% [-8.72, -2.20]; significant
  H3 fig 1992-2001: gap +2.24% [0.48, +3.98]; significant
  H3 fig 2002-2007: gap -3.99% [-7.21, -0.83]; significant
  H3 fig 2008-2015: gap +3.98% [1.38, +6.55]; significant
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
