# B3 | Species-linked origin contrasts across spatial blocks

Exploratory analysis, 20 December 2026. Among tropical fillers of rare floral neighbourhoods, do introductions have a larger mean phylogenetic path length to unrecorded mainland neighbours than natives (including endemics)? Compare the same island, target and filler colour × form × symmetry. Average species within origin, then contrasts within islands, then islands within each existing spatial block. Give each block equal weight. Missing records need not represent extinction.

## Joint conditional test

Enumerate labels jointly over all islands. Preserve counts by island and floral profile with the same assignment reused for every target. Hold geographically mixed species at their observed local statuses. The observed labelling is included once. Under the conditional null all admissible labellings are equally likely. The physical locations, species occurrences and distances stay fixed. No block signs are independently flipped.

For each assignment subtract each block's own null mean to get deviations b. The focal scaled score is sum(b) / sqrt(sum(b²)), zero for a zero vector. This ranks assignments like a one-sample t statistic, calibrated by enumeration. Compare absolute scores for a two-sided test and upper scores for the directional test. Also report unscaled centred mean tails and the upper tail for the count of positive raw block contrasts. All tails include ties. Frequencies store scores multiplied by 10^8 and rounded, checked against unrounded tails. Components link islands by shared filler species or block. They diagnose dependence without estimating an effective sample size. This design cannot address spatial dependence beyond the specified blocks or guarantee conditional exchangeability.

## Findings

Expanded proxy/strict/all/linked panel, 49 matched cells, 29 species (19 can switch), 11 islands, 6 blocks and 2 connected components. The observed difference was +46.63 against +10.73 expected. Scaled absolute p = 43/512, raw centred absolute p = 103/512. The unscaled upper tail was 25/512. All six block differences were positive in 72/512 configurations. Direction is consistent but evidence is sensitive to statistic and panel. Treat as exploratory. No adjustment for multiplicity.

Proxy uses congeneric means for missing tips. Event requires exact tips. All_genus applies genus resolution throughout. Strict adds GloNAF island candidates to tagged records. Explicit limits additions to lists with explicit naturalization. Block_counts fixes distinct introduced counts by block and profile. Unique_counts fixes distinct introduced counts by profile globally. Other checks omit mixed species, Acacia or Hawaii and rematch.

## Replay

Run python3 check.py in this folder. Actions computes probabilities and cross-checks v17 counts and island-weighted estimates from aggregates. To rebuild with private v16 inputs, place event_private.csv, proxy_private.csv and all_genus_private.csv in the working directory, create v18 there and run joint.py with NumPy and pandas. Output goes to v18/aggregate.json. Species and island records are excluded.
|panel|islands|blocks|components|observed|expected|N|P upper scaled|P abs scaled|P upper mean|P abs mean|P signs ≥ observed|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|proxy/tagged/all/linked|9|4|2|20.4707|0.9586|128|0.070312|0.140625|0.070312|0.140625|0.140625|
|proxy/strict/all/linked|11|6|2|46.6298|10.733|512|0.083984|0.083984|0.048828|0.201172|0.140625|
|proxy/strict/all/block_counts|11|6|2|46.6298|10.733|512|0.083984|0.083984|0.048828|0.201172|0.140625|
|proxy/strict/all/unique_counts|11|6|2|46.6298|9.4781|256|0.050781|0.050781|0.015625|0.164062|0.140625|
|proxy/strict/all/remove_mixed|11|6|3|38.3109|1.4237|512|0.072266|0.072266|0.037109|0.189453|0.205078|
|proxy/strict/all/omit_acacia|10|6|3|21.7898|3.382|96|0.104167|0.166667|0.104167|0.166667|0.229167|
|proxy/strict/noHAW/linked|5|4|3|62.2752|0.6753|160|0.118750|0.118750|0.062500|0.112500|0.225000|
|proxy/explicit/all/linked|10|5|2|48.8485|12.3394|512|0.072266|0.072266|0.048828|0.205078|0.140625|
|event/tagged/all/linked|4|3|3|42.6938|-0.0|24|0.083333|0.166667|0.166667|0.250000|0.166667|
|event/strict/all/linked|5|4|3|39.639|0.4018|24|0.083333|0.166667|0.166667|0.250000|0.166667|
|event/explicit/all/linked|4|3|3|42.6938|-0.0|24|0.083333|0.166667|0.166667|0.250000|0.166667|
|all_genus/tagged/all/linked|9|4|2|20.4656|0.9586|128|0.078125|0.156250|0.078125|0.156250|0.140625|
|all_genus/strict/all/linked|11|6|2|46.662|10.7777|512|0.087891|0.087891|0.052734|0.205078|0.140625|
|all_genus/explicit/all/linked|10|5|2|48.8871|12.393|512|0.076172|0.076172|0.052734|0.208984|0.140625|
