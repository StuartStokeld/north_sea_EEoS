## 1. The 53 taxa dropped under the v2 lookup (F-B8)

| status | taxa |
|---|---|
| now excluded as non-fish (F-B12) | 2 |
| resolved | 51 |

| status | fallback_level | taxa |
|---|---|---|
| now excluded as non-fish (F-B12) | NA | 2 |
| resolved | SL_needs_conversion | 1 |
| resolved | TL_direct | 25 |
| resolved | family_mean | 16 |
| resolved | family_mean_fishbase | 1 |
| resolved | genus_mean | 7 |
| resolved | genus_mean_fishbase | 1 |

| aphia_id | worms_name | individuals | hauls | status |
|---|---|---|---|---|
| 140658 | Ostrea edulis | 4 | 1 | now excluded as non-fish (F-B12) |
| 138281 | Todarodes | 1 | 1 | now excluded as non-fish (F-B12) |

## 2. v2 vs v3 coefficients (taxa with v2 coefficients)

| v2_taxa_with_coef | in_v3 | not_in_v3 | identical_a_b | W30_change_gt_10pct | b_outside_2.5_3.5 |
|---|---|---|---|---|---|
| 177 | 163 | 14 | 113 | 28 | 7 |

Flagged taxa (|W(30 cm) change| > 10% or b outside 2.5–3.5 in either lookup):

| aphia_id | taxon | a_v2 | b_v2 | a_v3 | b_v3 | W30_v2_g | W30_v3_g | W30_ratio | level_v2 | level_v3 | gt10 | b_out | N |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 158960 | Coryphaenoides rupestris | 0.204000 | 2.964 | 0.001640 | 3.000 | 4873.00 | 44.28 | 0.009086 | other_review | SL_needs_conversion | TRUE | FALSE | 9.00 |
| 126375 | Belone belone | 0.001000 | 3.010 | 0.008000 | 3.090 | 27.93 | 293.40 | 10.500000 | TL_direct | TL_direct | TRUE | FALSE | 23.00 |
| 105824 | Chimaera monstrosa | 0.007600 | 3.066 | 0.078000 | 2.957 | 256.80 | 1817.00 | 7.074000 | TL_direct | TL_direct | TRUE | FALSE | 378.90 |
| 127101 | Lycenchelys sarsii | 0.014580 | 2.832 | 0.004300 | 2.666 | 222.10 | 37.28 | 0.167900 | family_mean | TL_direct | TRUE | FALSE | 527.10 |
| 127312 | Maurolicus muelleri | 0.001640 | 3.961 | 0.006900 | 3.168 | 1163.00 | 329.90 | 0.283600 | TL_direct | TL_direct | TRUE | TRUE | 30380.00 |
| 127072 | Leptoclinus maculatus | 0.021030 | 2.160 | 0.001150 | 3.370 | 32.62 | 109.30 | 3.351000 | FL_needs_conversion | TL_direct | TRUE | TRUE | 16.00 |
| 126785 | Pterycombus brama | 0.002437 | 3.468 | 0.038370 | 3.000 | 322.80 | 1036.00 | 3.209000 | family_mean | SL_needs_conversion | TRUE | FALSE | 2.07 |
| 127118 | Lycodes vahlii | 0.014580 | 2.832 | 0.002360 | 3.179 | 222.10 | 117.10 | 0.527500 | family_mean | TL_direct | TRUE | FALSE | 16310.00 |
| 105874 | Leucoraja fullonica | 0.002521 | 3.231 | 0.006500 | 3.130 | 149.20 | 273.10 | 1.830000 | genus_mean | TL_direct | TRUE | FALSE | 64.07 |
| 151523 | Sparus aurata | 0.009230 | 3.280 | 0.013200 | 3.022 | 645.90 | 384.60 | 0.595500 | TL_direct | TL_direct | TRUE | FALSE | 1.00 |
| 126426 | Engraulis encrasicolus | 0.003400 | 3.250 | 0.008000 | 2.860 | 215.10 | 134.20 | 0.623900 | TL_direct | TL_direct | TRUE | FALSE | 132000.00 |
| 126925 | Pomatoschistus lozanoi | 0.008530 | 2.919 | 0.010240 | 3.000 | 174.90 | 276.50 | 1.581000 | genus_mean | SL_needs_conversion | TRUE | FALSE | 2701.00 |
| 125999 | Pomatoschistus | 0.008530 | 2.919 | 0.008568 | 3.037 | 174.90 | 262.20 | 1.500000 | genus_mean | genus_mean | TRUE | FALSE | 26920.00 |
| 127193 | Artediellus atlanticus | 0.055400 | 2.290 | 0.076300 | 2.107 | 133.60 | 98.68 | 0.738600 | other_review | other_review | TRUE | TRUE | 2.00 |
| 126451 | Gaidropsarus argentatus | 0.007341 | 3.016 | 0.010090 | 3.000 | 209.60 | 272.40 | 1.300000 | genus_mean | SL_needs_conversion | TRUE | FALSE | 1.94 |
| 126878 | Crystallogobius linearis | 0.007716 | 3.238 | 0.008555 | 3.136 | 467.90 | 366.50 | 0.783300 | family_mean | family_mean | TRUE | FALSE | 98.00 |
| 105814 | Scyliorhinus canicula | 0.000300 | 3.615 | 0.001700 | 3.174 | 65.60 | 82.81 | 1.262000 | TL_direct | TL_direct | TRUE | TRUE | 33700.00 |
| 125930 | Callionymus | 0.034100 | 2.589 | 0.023110 | 2.643 | 227.40 | 185.10 | 0.814000 | genus_mean | genus_mean | TRUE | FALSE | 28.00 |
| 127203 | Myoxocephalus scorpius | 0.011400 | 3.104 | 0.005670 | 3.363 | 437.80 | 525.50 | 1.200000 | TL_direct | TL_direct | TRUE | FALSE | 24080.00 |
| 271564 | Leucoraja lentiginosa | 0.002521 | 3.231 | 0.003595 | 3.175 | 149.20 | 176.00 | 1.180000 | genus_mean | genus_mean | TRUE | FALSE | 2.00 |
| 127251 | Helicolenus dactylopterus | 0.022000 | 2.870 | 0.019500 | 2.948 | 381.70 | 441.00 | 1.155000 | TL_direct | TL_direct | TRUE | FALSE | 3859.00 |
| 127156 | Pegusa lascaris | 0.007000 | 3.130 | 0.005000 | 3.187 | 294.10 | 255.00 | 0.867100 | TL_direct | TL_direct | TRUE | FALSE | 7.00 |
| 127136 | Glyptocephalus cynoglossus | 0.001700 | 3.390 | 0.001820 | 3.330 | 172.90 | 151.00 | 0.873000 | TL_direct | TL_direct | TRUE | FALSE | 21270.00 |
| 105812 | Galeus melastomus | 0.002600 | 3.000 | 0.004000 | 2.910 | 70.20 | 79.39 | 1.131000 | TL_direct | TL_direct | TRUE | FALSE | 10.00 |
| 105923 | Squalus acanthias | 0.000770 | 3.371 | 0.000900 | 3.360 | 73.43 | 82.67 | 1.126000 | TL_direct | TL_direct | TRUE | FALSE | 13630.00 |
| 126822 | Trachurus trachurus | 0.017700 | 2.757 | 0.007600 | 3.038 | 208.80 | 233.70 | 1.119000 | TL_direct | TL_direct | TRUE | FALSE | 233100.00 |
| 105919 | Somniosus microcephalus | 0.005000 | 3.130 | 0.004420 | 3.135 | 210.10 | 188.60 | 0.897900 | TL_direct | TL_direct | TRUE | FALSE | 4.00 |
| 125992 | Lesueurigobius | 0.021420 | 2.657 | 0.015650 | 2.780 | 180.00 | 199.80 | 1.110000 | genus_mean | genus_mean | TRUE | FALSE | 14.00 |
| 126868 | Aphia minuta | 0.000710 | 3.550 | 0.000710 | 3.550 | 124.50 | 124.50 | 1.000000 | TL_direct | TL_direct | FALSE | TRUE | 287800.00 |
| 154675 | Lumpenus lampretaeformis | 0.016400 | 2.090 | 0.016400 | 2.090 | 20.05 | 20.05 | 1.000000 | TL_direct | TL_direct | FALSE | TRUE | 17080.00 |
| 126904 | Lesueurigobius friesii | 0.040610 | 2.146 | 0.040610 | 2.146 | 59.99 | 59.99 | 1.000000 | TL_direct | TL_direct | FALSE | TRUE | 381.30 |

Taxa with v2 coefficients absent from v3:

| aphia_id | name_v2 | a_v2 | b_v2 | level_v2 |
|---|---|---|---|---|
| 126175 | Sebastes | 0.010230 | 3.143 | genus_mean |
| 125659 | Atherina | 0.005485 | 3.110 | genus_mean |
| 127380 | Hippocampus hippocampus | 0.004000 | 2.949 | TL_direct |
| 126893 | Gobius paganellus | 0.008900 | 3.163 | TL_direct |
| 1019159 | Rajella lintea | 0.004870 | 3.000 | TL_direct |
| 126872 | Buenia jeffreysii | 0.005210 | 3.271 | TL_direct |
| 127145 | Lepidorhombus boscii | 0.003690 | 3.245 | TL_direct |
| 126030 | Chelon | 0.011540 | 3.003 | genus_mean |
| 273566 | Symphodus bailloni | 0.015500 | 3.017 | TL_direct |
| 126759 | Anarhichas minor | 0.001720 | 3.399 | type_unknown |
| 126279 | Acipenser sturio | 0.015500 | 2.823 | TL_direct |
| 126977 | Chelon labrosus | 0.010800 | 2.948 | TL_direct |
| 126890 | Gobius gasteveni | 0.010100 | 3.050 | TL_direct |
| 126224 | Hippocampus | 0.005200 | 2.840 | genus_mean |

## 3. HL: 9 April vs 9 November 2026 download (Q1 1985–2015, after import filters)

| download | rows | hauls | taxa | sum_HLNoAtLngt | sum_HLNoAtLngt_x_SubFactor | exact_duplicate_rows |
|---|---|---|---|---|---|---|
| 9 Apr 2026 | 1372057 | 12389 | 266 | 130448810 | 141350210 | 4097 |
| 9 Nov 2026 (without sex/category) | 1372064 | 12389 | 267 | 130173870 | 141350220 | 4097 |
| 9 Nov 2026 | 1372064 | 12389 | 267 | 130173870 | 141350220 | 5 |

| hauls_both | only_april | only_nov | hauls_with_any_change | hauls_rows_differ | hauls_counts_differ |
|---|---|---|---|---|---|
| 12389 | 0 | 0 | 51 | 6 | 47 |

Changed hauls by country × year:

| Country | Year | hauls_changed | only_apr | only_nov | rows_apr | rows_nov | n_apr | n_nov |
|---|---|---|---|---|---|---|---|---|
| GB-SCT | 2014 | 3 | 0 | 0 | 693 | 697 | 22008 | 22008 |
| GB-SCT | 2015 | 48 | 0 | 0 | 8496 | 8499 | 340385 | 340399 |

## 4. GATE 1 effort alignment (exactly 30 min)

| hl | hl_hauls | hh_match_rate | kept | kept_with_StatRec | kept_with_Gear_StNo |
|---|---|---|---|---|---|
| April HL + Nov HH (Branch A) | 12389 | 1 | 10406 | NA | NA |
| Nov HL + Nov HH (Branch B) | 12389 | 1 | 10406 | 10406 | 10406 |

| effort_reason | DataType | April HL + Nov HH (Branch A) | Nov HL + Nov HH (Branch B) |
|---|---|---|---|
| ambiguous_hh_key | (none) | 9 | 9 |
| duration | C | 1735 | 1735 |
| duration | P | 10 | 10 |
| duration | R | 196 | 196 |
| invalid | C | 27 | 27 |
| invalid | R | 6 | 6 |
| kept | C | 8771 | 8771 |
| kept | P | 92 | 92 |
| kept | R | 1543 | 1543 |

Raw-count check (Nov, after conversion):

| DataType | group | n_hauls | n_rows | n_rows_subfactor_ne_1 | pct_rows_nonint_reported | pct_rows_nonint_raw | n_hauls_any_nonint_raw |
|---|---|---|---|---|---|---|---|
| C | C (30 min) | 8771 | 975788 | 0 | 2.846 | 14.644 | 6107 |
| P | P | 92 | 16124 | 1277 | 0.000 | 7.635 | 45 |
| R | R | 1543 | 147026 | 49884 | 0.000 | 16.771 | 561 |

## 5. In-house identifiers vs FishGlob (kept hauls also in FishGlob)

| kept_hauls | in_fishglob | not_in_fishglob | haul_id_identical | statrec_identical |
|---|---|---|---|---|
| 10406 | 10172 | 234 | 10077 | 10172 |

