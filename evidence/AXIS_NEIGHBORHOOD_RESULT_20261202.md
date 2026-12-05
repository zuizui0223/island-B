# Axis allocation of rare-profile neighborhood coverage — 2 December 2026

[Run 46820771418](https://github.com/zuizui0223/island/actions/runs/46820771418) SUCCESS; source commit e62450ca3bb067d4cc49262c0b2c88cf672723c7; [anonymous artifact 15575882646](https://github.com/zuizui0223/island/actions/runs/46820771418/artifacts/15575882646). Downloaded ZIP: single member, CRC valid, SHA256 42b1151c2e6522a749a74e744bece5bfbc564f630e8ce47ad766c300b07fdd39 matches metadata. Inner anonymous_axis_neighborhood.json SHA256 4aa0f7069809f49286bc182d80971cbd012a8ab729759d46cfd3feb9ea67d22b. 480 prior raw endpoint estimates replayed (absolute tolerance 1e-10), original cohort counts and all 8 subset monotonicity/additivity checked. Original 2,234 Direct species / 100 profiles / 928 island parent, protected artifact 10058653212. This is a post-result accounting diagnostic, not a causal analysis or replacement for the failed five-genus primary.

For each observed reference profile, C(S) is expected coverage by an exact match or a single mismatch on an axis in S. Exact genus-sampling expectation uses the normalized elementary symmetric DP. The three-axis Shapley allocation of C(all)−C(empty) averages increments across all six axis orders. Contributions are nonnegative for a single roster, but island-minus-source differences may be negative. Axis-only coverage is **not** the marginal diversity of that trait: e.g., permitting a form mismatch requires matching colour AND symmetry. No new biological profile is generated in this calculation.

## Rare reference: island minus donor allocation

Percent points; block-equal [95% interval] / first-source-equal [95% interval]. The three contributions sum to the neighbor-only difference (rounding). All slots as fixed. North = northern midlatitude; south = southern extratropical. † historical 10/5/5 gate met but stricter later 30/10/10 fails.

| Scope/region/n | N / blocks / sources | Rarity | Neighbor-only | Colour | Form | Symmetry |
|---|---|---|---|---|---|---|
| Broad north 10 | 742/52/65 | species | −2.509 [−3.866,−1.154] / −2.393 [−3.628,−1.158] | −.236 [−.890,.431] / −.597 [−1.244,−.024] | −2.104 [−2.967,−1.307] / −1.862 [−2.635,−1.113] | −.169 [−.521,.158] / +.067 [−.230,.352] |
| Broad north 10 | same | genera | −2.553 [−3.830,−1.278] / −2.452 [−3.695,−1.217] | −.391 [−1.076,.290] / −.740 [−1.409,−.124] | −2.092 [−2.899,−1.263] / −1.925 [−2.718,−1.114] | −.070 [−.358,.201] / +.213 [−.040,.464] |
| Broad north 15 | 742/52/65 | species | −3.481 [−5.137,−1.745] / −3.235 [−4.795,−1.709] | −.136 [−1.004,.793] / −.605 [−1.387,.137] | −3.107 [−4.323,−1.969] / −2.684 [−3.731,−1.635] | −.238 [−.672,.187] / +.054 [−.351,.427] |
| Broad north 15 | same | genera | −3.496 [−5.148,−1.991] / −3.303 [−4.750,−1.813] | −.334 [−1.195,.573] / −.745 [−1.500,−.047] | −3.058 [−4.125,−1.987] / −2.812 [−3.871,−1.824] | −.104 [−.470,.224] / +.254 [−.066,.555] |
| Broad tropics 10 | 106/42/36 | species | −2.209 [−3.555,−.889] / −2.076 [−3.414,−.751] | −1.515 [−2.302,−.716] / −1.446 [−2.228,−.621] | −.889 [−1.762,.011] / −.719 [−1.655,.177] | +.195 [−.232,.635] / +.089 [−.377,.538] |
| Broad tropics 10 | same | genera | −2.874 [−4.034,−1.698] / −2.762 [−3.978,−1.647] | −1.214 [−1.998,−.476] / −1.222 [−2.003,−.422] | −1.657 [−2.553,−.778] / −1.475 [−2.407,−.533] | −.002 [−.362,.336] / −.065 [−.423,.276] |
| Broad tropics 15 | 106/42/36 | species | −3.030 [−4.697,−1.302] / −2.840 [−4.505,−.996] | −1.765 [−2.709,−.682] / −1.673 [−2.658,−.559] | −1.419 [−2.460,−.438] / −1.194 [−2.260,−.074] | +.154 [−.464,.719] / +.028 [−.603,.629] |
| Broad tropics 15 | same | genera | −3.965 [−5.438,−2.503] / −3.794 [−5.489,−2.326] | −1.275 [−2.254,−.314] / −1.296 [−2.307,−.276] | −2.615 [−3.693,−1.620] / −2.349 [−3.522,−1.283] | −.075 [−.548,.392] / −.149 [−.628,.299] |
| Broad south 10† | 26/13/11 | species | −.157 [−2.314,1.855] / −.319 [−2.011,1.449] | +.243 [−1.229,1.901] / −.672 [−2.279,.811] | −.406 [−2.674,1.550] / +.063 [−2.254,2.027] | +.007 [−.659,.799] / +.290 [−.579,1.338] |
| Broad south 10† | same | genera | −.272 [−2.397,1.545] / −1.196 [−3.271,.416] | −.302 [−1.718,1.079] / −1.220 [−2.475,−.000] | +.244 [−1.801,1.796] / −.018 [−2.240,2.027] | −.214 [−.752,.364] / +.042 [−.675,.798] |
| Broad south 15† | 26/13/11 | species | −1.624 [−4.005,.902] / −1.899 [−4.045,.221] | +.273 [−2.035,2.765] / −1.057 [−3.440,1.303] | −1.832 [−4.823,.791] / −1.172 [−4.501,1.475] | −.066 [−1.041,1.092] / +.330 [−.940,1.726] |
| Broad south 15† | same | genera | −1.333 [−4.227,1.330] / −2.700 [−5.488,−.450] | +.013 [−2.210,2.055] / −1.384 [−3.402,.526] | −1.022 [−3.926,1.170] / −1.355 [−4.501,1.061] | −.324 [−1.048,.461] / +.039 [−.871,1.063] |
| Native north 10 | 67/16/23 | species | +.328 [−1.556,2.275] / +.635 [−.999,2.122] | +.088 [−.760,.900] / +.144 [−.476,.746] | −.408 [−1.929,.952] / −.317 [−1.573,.783] | +.648 [.210,1.164] / +.809 [.497,1.146] |
| Native north 10 | same | genera | −.247 [−2.044,1.586] / +.316 [−1.169,1.737] | −.290 [−1.156,.443] / −.156 [−.787,.382] | −.563 [−2.215,1.019] / −.321 [−1.701,.973] | +.606 [.246,1.006] / +.793 [.516,1.090] |
| Native north 15 | 67/16/23 | species | +.188 [−2.170,2.537] / +.483 [−1.430,2.378] | +.058 [−1.127,1.105] / +.117 [−.720,.875] | −.673 [−2.674,1.089] / −.677 [−2.300,.894] | +.803 [.244,1.477] / +1.043 [.642,1.459] |
| Native north 15 | same | genera | −.284 [−2.500,1.824] / +.228 [−1.547,2.056] | −.372 [−1.497,.524] / −.214 [−.979,.480] | −.666 [−2.609,1.236] / −.584 [−2.150,.893] | +.755 [.296,1.269] / +1.027 [.710,1.382] |
| Native tropics 10† | 17/10/9 | species | −1.717 [−4.283,.838] / −2.630 [−4.921,−.451] | −1.953 [−3.422,−.553] / −1.923 [−3.224,−.248] | −.239 [−2.109,1.754] / −.556 [−2.459,1.375] | +.475 [−.441,1.430] / −.150 [−.981,.835] |
| Native tropics 10† | same | genera | −2.254 [−4.611,.129] / −2.963 [−5.434,−.856] | −1.499 [−3.027,−.114] / −1.612 [−3.138,−.118] | −1.077 [−3.093,1.301] / −1.165 [−3.485,1.248] | +.323 [−.383,1.163] / −.186 [−.791,.512] |
| Native tropics 15† | 17/10/9 | species | −1.604 [−4.536,1.351] / −2.532 [−5.372,−.025] | −2.271 [−3.990,−.582] / −2.045 [−3.876,.268] | +.082 [−2.072,2.184] / −.256 [−2.348,2.043] | +.584 [−.622,1.951] / −.231 [−1.305,.966] |
| Native tropics 15† | same | genera | −2.285 [−4.855,.387] / −2.984 [−5.994,−.155] | −1.714 [−3.455,.088] / −1.730 [−3.476,.325] | −.975 [−3.373,1.545] / −.998 [−3.771,1.777] | +.404 [−.572,1.484] / −.255 [−1.050,.659] |
| Broad north high 10/15 | 53/7/3 | both | NA | NA | NA | NA |
| Native south 10/15 | 3/3/2 | both | NA | NA | NA | NA |

## Common reference: broad 15 genera

| Region / rarity convention | Neighbor-only | Colour | Form | Symmetry |
|---|---|---|---|---|
| North species | −.789 [−1.579,.018] / −1.323 [−1.928,−.711] | −.593 [−1.583,.385] / −.075 [−.845,.647] | +.129 [−1.128,1.429] / −.705 [−1.767,.201] | −.325 [−.659,−.003] / −.542 [−.802,−.268] |
| North genera | +1.474 [−.248,3.195] / +.832 [−.349,2.199] | −.173 [−1.249,.815] / −.087 [−1.101,.897] | +1.505 [−.752,3.678] / +.935 [−.722,2.548] | +.143 [−.383,.656] / −.016 [−.424,.420] |
| Tropical species | −.312 [−1.026,.372] / −.179 [−1.070,.712] | +.930 [−.012,1.892] / +.878 [−.182,1.913] | −1.928 [−2.951,−.831] / −1.797 [−2.915,−.576] | +.686 [.386,.980] / +.740 [.357,1.106] |
| Tropical genera | −6.194 [−7.901,−4.414] / −6.205 [−8.270,−4.175] | −2.620 [−3.512,−1.789] / −2.626 [−3.633,−1.705] | −4.136 [−5.478,−2.702] / −4.171 [−5.747,−2.467] | +.562 [−.044,1.143] / +.592 [−.159,1.317] |

All remaining common-bin, side-specific, axis-only and leave-one-axis-out estimates and intervals retained in the authenticated anonymous aggregate. For species-defined north rare n15, form-only difference −3.227 [−4.485,−1.971] block and −2.772 [−3.905,−1.695] source; form leave-out −3.011 [−4.104,−1.956] and −2.632 [−3.634,−1.664]. In tropical species-defined n15, colour-only −2.221 [−3.340,−1.001] / −2.081 [−3.280,−.855] and form-only −1.720 [−2.941,−.602] / −1.440 [−2.747,−.146]. Thus overlap handling alone does not produce the rare-bin patterns.

**Interpretation:** broad northern rare neighbor deficit is predominantly allocated to form (89.3% of net species-defined block deficit; arithmetic share, not causal or uncertainty-tested proportion); tropical colour and form both contribute under both rarity definitions at n15, but their relative ranking changes with the bin definition. The northern native roster does not retain the rare form deficit and has positive symmetry contribution under both definitions and n. Tropical native support is limited. Common-bin effects, including tropical form deficits, rule out equating the rare-bin result with demonstrated rarity specificity. A direct paired rare-minus-common test and regional contrast are required; comparing marginal intervals is not such a test. More importantly a form-permitted mismatch requires matched colour/symmetry; it does not identify a marginal reduction in flower-form diversity. Distinguish composition of individual traits from their within-genus joint arrangement in the next diagnostic. No causal interpretation, independent replication, new primary claim or native generality.
