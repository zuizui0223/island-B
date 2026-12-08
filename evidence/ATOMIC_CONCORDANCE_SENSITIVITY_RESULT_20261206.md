# Fixed-reference atomic-concordance sensitivity — completed 6 December 2026

[Protocol](ATOMIC_CONCORDANCE_SENSITIVITY_PROTOCOL_20261206.md). [Successful run 47616854981](https://github.com/zuizui0223/island/actions/runs/47616854981), job 145978838146, [source commit 8713eba](https://github.com/zuizui0223/island/commit/8713eba91496e37812a3c363faa43d2561a79a8f). Anonymous artifact 15973842619, 53,794-byte ZIP, reported SHA256 `b81fa93185b26e778702c2c6569d411f5718598669817f4afb37472111e8ff61`. Counts and intervals transcribed programmatically from successful job logs; the artifact itself has not been independently downloaded here.

The first run 47616769192 failed after successful source and synthetic gates with a pandas AttributeError. Restricting the historical join input to explicit key/state/quality columns removed a resolution-status column collision; the rerun succeeded without changing reference, endpoint or support criteria. All five frozen input hashes and prior geometry/native-frame receipts were authenticated. All 240 original point estimates replayed, maximum absolute difference 1.74e-17. Of 2,234 historical species, 2,029 meet the later exact three-state concordance and nonempty candidate-lineage rule; 99 of 100 original profile centers remain represented, including 28/29 species-rare and 36/37 genus-rare centers. Rarity bins remain frozen.

## Common-support neighborhood-only effects

All numbers are percentage-point differences, with 95% conditional group-bootstrap intervals. Old and new estimates use identical restricted-eligible island cohorts. Change is paired new minus old. These are not equivalence tests, causal estimates, or original-evidence validation.

| Design | Group weight | Endpoint | Original on common cohort | Concordant roster | Paired change |
|---|---|---|---:|---:|---:|
| PANEL 15 broad northern_midlatitude | block | genera / B | -3.63 [-5.24, -2.00] | -4.97 [-7.00, -3.07] | -1.34 [-1.97, -0.81] |
| PANEL 15 broad northern_midlatitude | block | species / B | -3.44 [-5.30, -1.71] | -4.88 [-6.89, -2.96] | -1.44 [-2.06, -0.88] |
| PANEL 15 broad northern_midlatitude | source | genera / B | -3.06 [-4.54, -1.60] | -4.24 [-6.00, -2.54] | -1.18 [-1.72, -0.70] |
| PANEL 15 broad northern_midlatitude | source | species / B | -2.88 [-4.51, -1.34] | -4.05 [-5.91, -2.30] | -1.17 [-1.71, -0.65] |
| PANEL 15 broad tropical | block | genera / B | -3.74 [-5.18, -2.28] | -3.70 [-5.16, -2.22] | 0.04 [-0.12, 0.19] |
| PANEL 15 broad tropical | block | species / B | -2.76 [-4.36, -1.13] | -2.75 [-4.36, -1.07] | 0.02 [-0.17, 0.20] |
| PANEL 15 broad tropical | source | genera / B | -3.55 [-4.98, -1.99] | -3.49 [-4.97, -1.89] | 0.06 [-0.13, 0.24] |
| PANEL 15 broad tropical | source | species / B | -2.57 [-4.15, -0.81] | -2.53 [-4.14, -0.66] | 0.05 [-0.18, 0.28] |
| PANEL 15 native northern_midlatitude | block | genera / N_minus_B | 1.09 [-0.34, 2.61] | 0.35 [-1.37, 2.26] | -0.74 [-1.35, -0.11] |
| PANEL 15 native northern_midlatitude | block | genera / N | -0.42 [-2.44, 1.52] | -1.93 [-4.45, 0.24] | -1.52 [-2.49, -0.69] |
| PANEL 15 native northern_midlatitude | block | species / N_minus_B | 1.58 [0.20, 3.22] | 0.92 [-0.78, 2.85] | -0.66 [-1.34, -0.05] |
| PANEL 15 native northern_midlatitude | block | species / N | 0.45 [-1.66, 2.51] | -1.10 [-3.89, 1.26] | -1.56 [-2.66, -0.58] |
| PANEL 15 native northern_midlatitude | source | genera / N_minus_B | 0.86 [0.01, 1.82] | -0.04 [-1.15, 1.19] | -0.90 [-1.39, -0.43] |
| PANEL 15 native northern_midlatitude | source | genera / N | 0.42 [-1.29, 2.15] | -0.67 [-2.74, 1.16] | -1.09 [-1.94, -0.37] |
| PANEL 15 native northern_midlatitude | source | species / N_minus_B | 1.26 [0.29, 2.37] | 0.35 [-0.84, 1.67] | -0.91 [-1.47, -0.40] |
| PANEL 15 native northern_midlatitude | source | species / N | 0.64 [-1.07, 2.54] | -0.54 [-2.69, 1.58] | -1.17 [-2.09, -0.31] |
| PANEL 15 native tropical | block | genera / N_minus_B | -1.83 [-3.40, -0.36] | -1.82 [-3.32, -0.40] | 0.01 [-0.15, 0.17] |
| PANEL 15 native tropical | block | genera / N | -4.25 [-7.22, -1.37] | -4.20 [-7.09, -1.39] | 0.05 [-0.14, 0.23] |
| PANEL 15 native tropical | block | species / N_minus_B | -1.68 [-3.14, -0.30] | -1.74 [-3.16, -0.34] | -0.05 [-0.17, 0.06] |
| PANEL 15 native tropical | block | species / N | -3.26 [-5.90, -0.50] | -3.33 [-6.02, -0.56] | -0.07 [-0.28, 0.14] |
| PANEL 15 native tropical | source | genera / N_minus_B | -1.90 [-3.77, -0.22] | -1.91 [-3.72, -0.31] | -0.01 [-0.18, 0.19] |
| PANEL 15 native tropical | source | genera / N | -4.32 [-6.76, -2.01] | -4.21 [-6.52, -2.01] | 0.11 [-0.13, 0.36] |
| PANEL 15 native tropical | source | species / N_minus_B | -1.91 [-3.55, -0.41] | -1.98 [-3.57, -0.48] | -0.07 [-0.20, 0.07] |
| PANEL 15 native tropical | source | species / N | -3.59 [-5.79, -1.55] | -3.58 [-5.78, -1.49] | 0.01 [-0.25, 0.28] |
| REGIONAL 15 broad | block | genera / B | -0.11 [-2.38, 2.16] | 1.27 [-1.29, 3.78] | 1.38 [0.78, 2.00] |
| REGIONAL 15 broad | block | species / B | 0.68 [-1.75, 3.18] | 2.13 [-0.47, 4.80] | 1.46 [0.84, 2.09] |
| REGIONAL 15 broad | source | genera / B | -0.48 [-2.56, 1.57] | 0.75 [-1.52, 3.05] | 1.24 [0.68, 1.78] |
| REGIONAL 15 broad | source | species / B | 0.31 [-1.97, 2.65] | 1.52 [-0.97, 3.99] | 1.21 [0.66, 1.77] |
| REGIONAL 15 native | block | genera / B | -0.91 [-3.97, 2.45] | -0.10 [-3.58, 3.94] | 0.81 [-0.08, 1.91] |
| REGIONAL 15 native | block | genera / G_minus_E | -2.68 [-4.71, -0.79] | -2.16 [-4.43, 0.01] | 0.52 [-0.16, 1.16] |
| REGIONAL 15 native | block | genera / N_minus_B | -2.92 [-5.16, -0.89] | -2.17 [-4.60, 0.19] | 0.75 [0.06, 1.42] |
| REGIONAL 15 native | block | genera / N | -3.83 [-7.40, -0.40] | -2.27 [-5.88, 1.31] | 1.56 [0.60, 2.53] |
| REGIONAL 15 native | block | species / B | -0.45 [-3.62, 2.94] | 0.43 [-3.10, 4.21] | 0.88 [-0.04, 1.92] |
| REGIONAL 15 native | block | species / G_minus_E | -2.77 [-4.85, -0.84] | -2.32 [-4.61, -0.19] | 0.45 [-0.23, 1.13] |
| REGIONAL 15 native | block | species / N_minus_B | -3.26 [-5.42, -1.25] | -2.66 [-5.03, -0.39] | 0.61 [-0.08, 1.30] |
| REGIONAL 15 native | block | species / N | -3.71 [-7.09, -0.39] | -2.23 [-5.97, 1.51] | 1.48 [0.43, 2.62] |
| REGIONAL 15 native | source | genera / B | -1.98 [-4.74, 0.92] | -1.67 [-4.60, 1.56] | 0.30 [-0.38, 1.09] |
| REGIONAL 15 native | source | genera / G_minus_E | -2.52 [-4.57, -0.67] | -1.81 [-4.01, 0.10] | 0.71 [0.21, 1.21] |
| REGIONAL 15 native | source | genera / N_minus_B | -2.77 [-4.77, -0.82] | -1.87 [-4.01, 0.11] | 0.89 [0.38, 1.44] |
| REGIONAL 15 native | source | genera / N | -4.74 [-7.64, -1.78] | -3.55 [-6.49, -0.49] | 1.20 [0.40, 2.06] |
| REGIONAL 15 native | source | species / B | -1.07 [-3.96, 1.85] | -0.72 [-3.81, 2.52] | 0.35 [-0.31, 1.13] |
| REGIONAL 15 native | source | species / G_minus_E | -2.58 [-4.43, -0.74] | -1.88 [-3.88, 0.04] | 0.69 [0.13, 1.25] |
| REGIONAL 15 native | source | species / N_minus_B | -3.16 [-5.04, -1.30] | -2.33 [-4.33, -0.31] | 0.83 [0.26, 1.42] |
| REGIONAL 15 native | source | species / N | -4.23 [-6.95, -1.43] | -3.05 [-5.93, -0.11] | 1.18 [0.31, 2.16] |
| REGIONAL 10 broad | block | genera / B | -0.09 [-1.97, 1.82] | 1.16 [-1.04, 3.31] | 1.24 [0.73, 1.75] |
| REGIONAL 10 broad | block | species / B | 0.42 [-1.54, 2.45] | 1.78 [-0.32, 4.02] | 1.35 [0.83, 1.87] |
| REGIONAL 10 broad | source | genera / B | -0.35 [-2.07, 1.46] | 0.84 [-1.18, 2.96] | 1.20 [0.75, 1.68] |
| REGIONAL 10 broad | source | species / B | 0.21 [-1.56, 2.19] | 1.45 [-0.60, 3.71] | 1.23 [0.76, 1.74] |
| REGIONAL 10 native | block | genera / B | -0.93 [-4.01, 2.04] | -0.06 [-3.44, 3.53] | 0.88 [0.14, 1.77] |
| REGIONAL 10 native | block | genera / G_minus_E | -3.32 [-5.00, -1.61] | -3.30 [-5.22, -1.46] | 0.02 [-0.77, 0.69] |
| REGIONAL 10 native | block | genera / N_minus_B | -3.66 [-5.64, -1.59] | -3.53 [-5.75, -1.27] | 0.13 [-0.65, 0.84] |
| REGIONAL 10 native | block | genera / N | -4.60 [-8.24, -0.97] | -3.59 [-7.36, 0.34] | 1.01 [0.07, 1.91] |
| REGIONAL 10 native | block | species / B | -0.37 [-3.16, 2.48] | 0.57 [-2.49, 3.77] | 0.94 [0.22, 1.82] |
| REGIONAL 10 native | block | species / G_minus_E | -3.04 [-5.12, -0.89] | -3.02 [-5.12, -0.86] | 0.03 [-0.71, 0.66] |
| REGIONAL 10 native | block | species / N_minus_B | -3.44 [-5.78, -0.89] | -3.38 [-5.87, -0.67] | 0.06 [-0.67, 0.73] |
| REGIONAL 10 native | block | species / N | -3.81 [-7.80, 0.20] | -2.81 [-7.08, 1.44] | 1.00 [0.03, 1.98] |
| REGIONAL 10 native | source | genera / B | -2.19 [-4.71, 0.72] | -1.83 [-4.64, 1.53] | 0.36 [-0.16, 0.99] |
| REGIONAL 10 native | source | genera / G_minus_E | -2.95 [-4.90, -1.27] | -2.69 [-4.57, -1.02] | 0.26 [-0.45, 0.83] |
| REGIONAL 10 native | source | genera / N_minus_B | -3.26 [-5.33, -1.38] | -2.90 [-4.94, -0.99] | 0.37 [-0.35, 0.96] |
| REGIONAL 10 native | source | genera / N | -5.45 [-8.62, -2.18] | -4.73 [-8.04, -1.41] | 0.73 [-0.10, 1.48] |
| REGIONAL 10 native | source | species / B | -1.16 [-3.54, 1.53] | -0.71 [-3.36, 2.30] | 0.45 [-0.09, 1.08] |
| REGIONAL 10 native | source | species / G_minus_E | -2.67 [-4.67, -0.67] | -2.37 [-4.31, -0.50] | 0.30 [-0.41, 0.86] |
| REGIONAL 10 native | source | species / N_minus_B | -3.11 [-5.32, -0.81] | -2.76 [-4.91, -0.49] | 0.35 [-0.37, 0.94] |
| REGIONAL 10 native | source | species / N | -4.27 [-7.51, -0.79] | -3.47 [-6.83, 0.19] | 0.80 [-0.08, 1.72] |

## Interpretation

The broad rare-neighborhood deficit persists under both rarity definitions, both weights and n=10/15 in each region (16/16 restricted estimates have negative intervals). On identical n15 island cohorts (673 northern, 104 tropical), restriction strengthens the northern deficit by roughly 1.2–1.4 percentage points; tropical paired changes are small and uncertain. The broad regional contrast remains uncertain despite the positive restriction-induced change. In documented-native n15 cohorts (78 northern, 36 tropical), tropical deficits remain negative under both definitions and weights; northern intervals include zero. The absolute tropical-minus-northern N contrast attenuates by about 1.18–1.56 percentage points, and only the source-weighted n15 intervals exclude zero. For N−B, both weights retain negative species-rarity n15 intervals; genus-rarity n15 intervals include zero, but all four n10 intervals exclude zero. Regional G−E retains negative intervals at n10, but at n15 only block-weighted species rarity does. The post-result restriction therefore supports a robust broad neighborhood deficit and a persistent tropical documented-native deficit, but weakens the stronger n15 regional interpretation. Keep the failed primary and original native-resolution gate; do not promote this selected subset to a rights-cleared or independently verified dataset. Exact/radius-one and all full-cohort estimates are retained in the anonymous JSON artifact; this summary covers neighborhood-only contrasts. No new biological labels or rights decisions.
