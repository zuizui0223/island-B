# v159 — all-source species partner evidence and full-island climate opportunity
Article B only; fixed v157 reference, no Article A/main changes.

## Original GloBI replay
[Source run 52671399766](https://github.com/zuizui0223/island-B/actions/runs/52671399766), artifact 18207978902 SHA256 3f25239fcb7c461cec655d81e49aadd4f53cfcd26a82acc4a443d14e85049df4. Exact pinned original 24,577,183 records, 322,409 distinct cited positive species-link claims (265,284 flower-visit; 57,125 explicit pollination); 265,525 have valid coordinates. These are citation keys, not independently verified independent studies. No locality inference. Includes species-level claims whether foci are island plants or not. Rerun v158 trait_ontology.py on authenticated archive, owner-local. Fixed 622 endemic and 9510 other-native species-island observations:
- Positive classified visitor >=1: 27 → 32 endemic, 3165 → 3479 other-native.
- >=2 partners and >=2 distinct reference keys: 8 → 8 endemic, 2383 → 2672 other-native.
- Explicit pollination >=1: 2 → 7 endemic; >=2 partners/reference keys: zero endemic.
- 64-island fitted min1 carrier, 10 endemic rows; min2 59 islands, 3 endemic rows. Raw heterogeneity slope +0.724 and functional +0.101 in min1; paired contrast +0.623, within-panel Holm p=.0242. Sample-availability adjusted vs functional +0.010 (Holm p=1). Stricter min2 does not support a difference. Can't infer realized island-local interaction differentiation or pollination effectiveness.

## Within-island endemic distinctiveness
EN (endemic/nonendemic-native species pair) vs NN (two nonendemic-native species), same genus/island, at least one endemic and two nonendemic, equal island weights, two-way genus and spatial-block uncertainty. Pair counts are not independent sampling units. 231 genus-island rows, 24 islands, 145 genera, 17 spatial blocks; 1,921 species-island rows of which 480 endemic; 3,679 EN and 8,068 NN pairs. Average raw distance difference +0.212 (95% CI -0.011 to 0.435, p=.061). Observed-cell-climate corrected difference +0.430 (0.070 to 0.790, p=.022; planned 20-comparison Holm p=.445). Functional guild and color available on only 5 and 9 islands respectively, source sexual system on 7, strict documented partner portfolios on 3. No global driver fit meets existing support gates; no confirmed endemic-associated niche difference. Congeners not known sister species, endemicity not in-situ speciation.

## Full raster availability
Polygon and point WorldClim 2.1 30 arc-sec source receipts are byte-identical, same four raster hashes; area-weighted full polygon variance computed in v146. Standardize each variance with archived point extraction SD, then sum. Raw disparity is mean squared interspecific centroid distance. Relative = raw/(2*full polygon trace); excess = relative - mean reciprocal species cell count (independent area-weighted with-replacement sampling expectation, approximation); unscaled absolute excess uses same expected correction without dividing by opportunity. All island climate not necessarily accessible; ratio mathematically shares the environment denominator. Negative/weak ratio effects do not demonstrate ecological inhibition, nor absence of adaptive differentiation.

| matched model (standardized slopes) | native endemic count | raw climate | sampled-cell excess | whole-island raster excess relative | whole-island raster absolute excess | function |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| coordinates (109 islands) | .185 | .664 | -.075 | -.128 | .599 | — |
| legacy guild (78 islands) | .309 | .604 | -.176 | -.237 | .487 | .096 |
| sex system (72) | .127 | .765 | -.160 | -.208 | .703 | -.087 |
| vector mode (69) | .360 | .735 | -.179 | -.236 | .628 | -.031 |
| source guild (69) | .346 | .767 | -.155 | -.216 | .635 | .049 |
| positive partner min2 (59) | .707 | .722 | .049 | -.030 | .709 | .037 |

Coordinate-only raw contrast vs raster excess .792; count vs raster excess .313 (95% CI .165–.461, within-panel Holm p=.0131); raw and absolute excess are positive even after multiplicity, whereas raster ratio excess not confirmed as positive (negative coefficient, within-panel Holm p=.653). Heterogeneity adds held-block prediction on all five folds for endemic count and raw/absolute excess. The ratio metric cannot be equated with absolute ecological separation. Other isolation/terrain/biotic predictors included; all coefficients and held-block diagnostics retained, no selected positive results only. No corrected evidence that a broader opportunity envelope causes disproportionately larger climate separation. Relative and absolute differences should be interpreted together.

## Further structural functional trait acquisition
[52679576267](https://github.com/zuizui0223/island-B/actions/runs/52679576267) public GIFT v3.2 raw bibliographic acquisition, derivative and bias filters, exact API documented by GIFT (Denelle et al. 2023, doi:10.1111/2041-210X.14213) and GIFT data citation Weigelt et al. 2020 doi:10.1111/jbi.13623. Growth form, height, leaf and dispersal/seed/wood traits via metadata; retain original source/reference records and audit partial failures. Not yet integrated and no claimed coverage gain. Original sources must be checked and exact species names matched before fitting. Private targets never sent to API. Do not impute unknown species.

## Verification
Private original inputs, exact taxon names and raw joins remain owner-local. GitHub CI verifies anonymous whole-panel moment refits, source counts, support and pair/raster arithmetic; does not rerun spatial joins, raw trait fitting or clustered covariance. Local verification: 13 moments and 2079 coefficient/contrast checks passed. No claim of causal isolation, drift, gene flow, adaptive radiation, or evolutionary rate.
