# Article A–B SC genus-composition decomposition — authenticated result, 5 December 2026

[Protocol](ARTICLE_A_B_SC_GENUS_DECOMPOSITION_PROTOCOL_20261205.md), corrected source [3a80b01](https://github.com/zuizui0223/island/commit/3a80b013139ed9c91b08ab501426bd8d8276a93e); [run 47502072097](https://github.com/zuizui0223/island/actions/runs/47502072097) SUCCESS. Artifact 15924948515: 20,732-byte ZIP SHA256 `552a767c63d48ccd03702d2b545a3da8a53160ee196270a7ba4de0cfb1709561` matches GitHub metadata; single member CRC passed, anonymous_ab_sc_genus_decomposition.json (156,953 bytes) SHA256 `5d7c84f88b47ad995e95f6502ac74a94276fc1b25d962bdcfe45dd036fa6fa0a`. Verified actual bytes locally. All five frozen source hashes and corrected A geography verified; 48 historical native endpoint means replayed (max absolute error 4.34e-19), all 32 prior support panels and 288 prior SC point coefficients replayed (max 4.86e-17). Initial run 47502015165 failed with ValueError at line 176 because the global state vector was overwritten by a local coverage vector; correction only renamed the local vector. No endpoint/support/null change.

## Coefficient accounting

For the original standardized SC fraction, split into the average compatibility expected from the measured reference's genus-specific SC fractions and the deviation of actual roster composition within those genera. After the same area/climate/corrected isolation adjustment, both components use the original standardized SC coefficient's denominator; they sum exactly to that coefficient. This is arithmetic covariance attribution, not causal mediation or a coefficient from fitting the two components independently. Both block and first-source group resamples use the original common roster. Fixed donor and rarity bins unchanged.

Northern broad species-defined rare exact-profile gap, percentage points per SD of observed genus-equal SC. T = total, G = expected genus composition, W = within-genus deviation; 95% conditional cluster bootstrap intervals. The final column is G/T of point estimates only, not variance explained or a confidence interval.

| n / donor frame | Weight | T | G | W | G/T |
|---|---|---:|---:|---:|---:|
| 10 / original | Block | −0.1241 [−0.1918,−0.0412] | −0.0927 [−0.1546,−0.0271] | −0.0314 [−0.0709,+0.0162] | 74.7% |
| 10 / original | Source | −0.1542 [−0.2267,−0.0681] | −0.1271 [−0.1833,−0.0572] | −0.0271 [−0.0782,+0.0235] | 82.4% |
| 10 / SC measured | Block | −0.0916 [−0.1553,−0.0139] | −0.0710 [−0.1277,−0.0088] | −0.0206 [−0.0535,+0.0205] | 77.5% |
| 10 / SC measured | Source | −0.1225 [−0.1981,−0.0418] | −0.0957 [−0.1547,−0.0283] | −0.0268 [−0.0662,+0.0134] | 78.2% |
| 15 / original | Block | −0.1751 [−0.2844,−0.0509] | −0.1238 [−0.2128,−0.0286] | −0.0513 [−0.1087,+0.0120] | 70.7% |
| 15 / original | Source | −0.2181 [−0.3284,−0.0840] | −0.1763 [−0.2656,−0.0668] | −0.0418 [−0.1128,+0.0226] | 80.9% |
| 15 / SC measured | Block | −0.1268 [−0.2298,−0.0127] | −0.0909 [−0.1772,+0.0055] | −0.0360 [−0.0893,+0.0252] | 71.6% |
| 15 / SC measured | Source | −0.1766 [−0.2837,−0.0560] | −0.1362 [−0.2177,−0.0377] | −0.0404 [−0.1029,+0.0177] | 77.1% |

Northern broad n15 original donor has 731 islands / 51 blocks / 63 first sources. All eight W intervals include zero; G intervals are negative in seven of eight weights (not uniformly significant). All northern broad G/T point fractions 70.7–82.4%. Neither the genus-defined exact nor neighborhood-only result establishes a negative SC slope. The negative total slope does not generalize to northern documented-native or tropical broad frames; all tropical documented-native common-carrier models remain below support. The source JSON retains all 32 panels. The prior unselected original-floral endpoint on those same 731 islands was uncertain; paired selection slope change was not supported under both weights.

## Coherent within-genus exchange

All 759 directly SC/SI-measured species in 405 genera retain their original morphology and occurrences. Each of 999 exchanged label vectors preserves the observed number of SC species in each genus and applies the same label to the species across all islands. With expected genus SC and geographical controls held fixed, use the partial covariance statistic; maximum p across weights followed by Holm across four endpoints within each supported panel. None of 48 panel × endpoint tests passes Holm (minimum adjusted p=0.152). In the motivating north broad n15 original-donor species-exact panel, permutation p=0.302 block and 0.465 source; max p=0.465, Holm p=1. The other three endpoints also have Holm p=1 in that panel. These are dependent post-result conditional tests, not independent confirmations or proof of absence.

## Direct paired-genus species comparison

47 of 405 genera contain both SC and SI among the measured reference, totaling 220 species. Equal-genus SC-minus-SI contrasts of single-species metrics (not assemblage hit probabilities). Percentage points; 1,999 genus bootstrap draws, 999 coherent genus label exchanges.

| Endpoint | Contrast [95% interval] | Permutation p | Holm p |
|---|---:|---:|---:|
| Species-rare membership | 0 [0,0] | 1.000 | 1.000 |
| Species-rare one-mismatch-only coverage | −0.2791 [−0.7778,+0.2529] | 0.374 | 1.000 |
| Genus-rare membership | 0 [0,0] | 1.000 | 1.000 |
| Genus-rare one-mismatch-only coverage | −0.4469 [−1.1009,+0.2028] | 0.202 | 0.808 |

The exact-membership contrasts are degenerate on these recorded carriers; zero [0,0] is not precision about a biological equivalence or evidence of absence of rare phenotypes in all SC/SI lineages. Only 8/29 species-defined rare centers have any SC-measured reference carrier (5 with SC, 3 with SI); only 10/37 genus-defined rare centers do (7 SC, 4 SI; sets can overlap). Neither direct comparison nor coherent exchange supports an additional within-genus association; sparse measurements strongly constrain this inference.

## Rare-center concentration and interpretation

In the motivating 731-island gap, all 29 species-defined centers were included, 18 have nonzero absolute coefficient under each weight, 13 negative and five positive under block, 11 negative and seven positive under source. The largest absolute coefficient accounts for 29.2% / 39.7% of the sum of absolute coefficients, and the three largest 64.6% / 69.6% (block/source). Removing the three largest absolute contributions leaves negative point sums −0.0650 and −0.0399 pp/SD; no interval for that selection, no individual profile identified or significant-profile claim. Because coverage is island minus donor, the 18 contributing centers need not all have measured island SC carriers. The limited measured support and fixed donor must be distinguished.

The narrow negative compatibility association is mainly attributable, in the coefficient accounting, to recorded genus composition rather than a supported within-genus SC–floral profile relationship. This is not a causal genus-turnover effect, a demonstration of selfing syndrome, a phylogenetic test, or an explanation of the main B neighborhood contrast. It holds for the selected broad northern roster, not for a complete native flora. Do not equate genus SC expectation with genetic ancestry or isolate adaptation from documentation. The two original publication claims and failed primary/support gates remain unchanged. No protected identifiers, new labels, permissions or raw releases. A–B bridge is a supporting, exploratory cross-study diagnostic housed once with B's evidence/SI, not another independent empirical article.

Next targeted check: the observed coefficient is for a source-relative gap, not the focal flora alone. Partition focal and donor slopes and selection of genera versus species within the measured-carrier restriction, preserving the original same-island models. See the [fixed side-accounting protocol](ARTICLE_A_B_SC_SIDE_ACCOUNTING_PROTOCOL_20261205.md).
