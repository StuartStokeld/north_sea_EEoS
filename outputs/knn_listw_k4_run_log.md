# k-NN spatial weights build — run log

Spec A: k-nearest-neighbour weights for lagged FP_between.
k = 4; tie_tol_km = 1.0e-06

## Inputs
Panel: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/h2_rectangle_panel.rds
Centroid source: ICES DBF SOUTH/WEST + half cell (0.5° lat × 1° lon)
Row order: panel$stat_rec (158 rectangles)

## Weights summary
N = 158; n_isolated = 0; mean neighbours = 4.000; k = 4; style = W; zero.policy = TRUE
CRS / distance: GCS_WGS_1984 (geographic degrees; great-circle distances in km)
Symmetry: left asymmetric (k-NN directed)
Tie-break audit: 15 rectangle(s) with |dist_k - dist_{k+1}| <= tie_tol_km (1.0e-06)
  34F1: dist_k=86.999831 km, dist_k+1=86.999831 km; neighbours=33F1|35F1|34F2|35F0
  35F4: dist_k=86.403214 km, dist_k+1=86.403214 km; neighbours=34F4|36F4|35F3|36F3
  36F0: dist_k=85.805657 km, dist_k+1=85.805657 km; neighbours=35F0|37F0|36F1|37E9
  36F5: dist_k=85.805657 km, dist_k+1=85.805657 km; neighbours=37F5|36F4|36F6|37F4
  36F6: dist_k=85.805657 km, dist_k+1=85.805657 km; neighbours=37F6|36F5|36F7|37F5
  38E9: dist_k=84.608384 km, dist_k+1=84.608384 km; neighbours=37E9|39E9|38F0|39E8
  40E8: dist_k=83.409369 km, dist_k+1=83.409369 km; neighbours=39E8|41E8|40E9|41E7
  43E8: dist_k=81.610696 km, dist_k+1=81.610696 km; neighbours=42E8|44E8|43E9|44E7
  44E7: dist_k=81.011841 km, dist_k+1=81.011841 km; neighbours=45E7|44E6|44E8|45E6
  44F5: dist_k=81.610696 km, dist_k+1=81.610696 km; neighbours=43F5|44F4|45F4|43F4
  45F4: dist_k=81.011841 km, dist_k+1=81.011841 km; neighbours=44F4|45F3|46F3|44F3
  48E7: dist_k=79.220120 km, dist_k+1=79.220120 km; neighbours=47E7|48E8|49E8|47E6
  51E9: dist_k=77.439989 km, dist_k+1=77.439989 km; neighbours=51E8|51F0|50E9|50E8
  51F0: dist_k=77.439989 km, dist_k+1=77.439989 km; neighbours=51E9|51F1|50F0|50E9
  51F1: dist_k=77.439989 km, dist_k+1=77.439989 km; neighbours=51F0|51F2|50F1|50F0
Centroid vs Couce mean coordinate offset (degrees): mean=0.0000, max=0.0000

## Outputs
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/knn_listw_k4.rds
Saved: /Users/stuartstokeld/Projects/north_sea_EEoS/outputs/knn_listw_k4_audit.csv
