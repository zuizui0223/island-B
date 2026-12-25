# v55 standalone northern island–donor floral connectivity
Protocol frozen 434c34ae0e3e33df9fd5d7116f5f4297a10769e1 after coverage-only v54 but before graph outcomes. This is a separate estimand; no pass or revision of failed v53/v54 area gate. 491 North island-donor pairs, 26 spatial blocks /31 first donors, original coverage caliper <=1.25 and n=30 per side. Owner-local verified protected archive, original 2234 species and 100 three-axis profiles. No manuscript, area or tropical analyses.

Nodes = unique occupied exact categorical color/form/symmetry combinations, edges exactly one mismatch, no empty intermediates. Isolate and largest component fractions equally weighted by node; results percentage points. Species draws 512 per pair; all 491 >=90% valid (actually all 251392 valid). Equal-k sensitivity resamples equally many occupied profiles within species draw pair. Breadth/spread match independent species draw sets without replacement on equal k, exact number of distinct states on every axis, mean pairwise Hamming (unweighted nodes) difference <=0.05. 472 pairs retained with >=32 matches, 23 blocks, 29 donors; 112902 matched draws, median 261.5 per pair; mean matched absolute spread discrepancy 0.013059, max 0.05. Exact-k and breadth matching condition on observed occupied graphs, not biological loss. Coverage ratios refer to raw recorded rosters, not true completeness; native mainland versus recorded island flora asymmetry remains. No measured pollination function.

| Rarefaction / matching | Island isolates % | Donor isolates % | Island-minus-donor isolation pp [97.5% interval] | Island giant % | Donor giant % | Donor-minus-island giant pp [97.5% interval] |
|---|---:|---:|---:|---:|---:|---:|
| 30 species | 8.204 | 7.579 | +0.626 [0.181,1.167] | 71.616 | 71.208 | -0.408 [-2.108,1.845] |
| equal k | 11.116 | 9.041 | +2.075 [1.321,3.000] | 66.524 | 68.359 | +1.835 [-0.066,3.741] |
| equal k, breadth and spread | 8.392 | 7.276 | +1.116 [0.313,1.862] | 71.236 | 70.823 | -0.413 [-1.391,0.879] |

Positive signs = more fragmentation. Confidence intervals approximate conditional cluster multiplier percentile envelopes using 1999 resamples for spatial blocks and first sources, 97.5% each endpoint (Bonferroni two endpoint family), equal island weights. Repeated draw sets not independent samples. Primary pass FALSE, practical-equivalence FALSE (giant lower extends slightly beyond -2), conditional pass FALSE, both support gates TRUE, not saturated. A small positive isolate difference persists when matching count and breadth/spread, but falls below practical 2pp and no accompanying largest-component reduction. Hence whole-space fragmentation hypothesis not established, not a proof of exact equivalence. Equal-k only effect stronger; must not substitute for conditional breadth/spread result. Conditional comparison captures categorical marginal state richness and mean Hamming spread, not continuous functional richness, actual ecological function or historical extinction. No inference on smaller islands or tropical region due failed area gate and no tropical test. 

Owner-local replay:
```sh
python analysis/b_connectivity_v55/run.py --private-pickle PRIVATE_V49 --archive PRIVATE_ARCHIVE --output EXISTING_PRIVATE_OUTPUT
```
CI synthetic graph and matching fixtures and aggregate hashes/decision arithmetic; does not run owner-local biological raw data.
