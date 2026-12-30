# v174: Where do island lineages split? Overlapping and disjoint daughter endpoints

Continuation of B v173 (52a461e068247b21bbe6ae0cdd58275df3515614); no changes to Article A or main.

## Exact reconstruction on the fixed carriers
The v172 range model uses independent binary occupancy CTMCs per island and exact marginal/edge posterior probabilities. At each binary node, use the eight joint endpoint probabilities for the local parent and two immediate daughters; daughters are conditionally independent given the parent state. Products across areas yield:
- binary regional split: parental endpoint and both daughter endpoints have nonempty local ranges.
- overlapping vs disjoint: daughter endpoints share at least one island vs none. These partition binary regional splits exactly.
- ancestral shared overlap: all three endpoints share at least one island.
- strict same singleton: all three endpoints occupy the identical single island, no others.
- disjoint retained: daughter endpoints are disjoint and each retains at least one parental island. This is a much stricter, vicariance-like endpoint proxy.
- unresolved polytomies: separate from binary events; not arbitrarily dichotomized.
- local lineage time and multi-area lineage time: integrate via conditional CTMC bridges and the probability of at least one or at least two occupied islands. Alternative opportunity denominators for strict-single and disjoint-retained separately.

Endpoint distributions may change along a branch and cannot determine the location or mechanism at the instant of cladogenesis. Root local range is empty, fixed gain/loss assumptions as in v172, not inferred speciation or dispersal hazards. Geographic clusters are complete-link 250 or 500 km diameters, not necessarily named oceanic archipelagos. The evidence does not directly estimate pollen or gene flow. The rare disjoint-retained event and overlap proportion are particularly sensitive to range transition assumptions. Independent enumeration includes three-area histories, multifurcations and unknown absences. All existing v172 counts, likelihood and exposures must be identical for every replayed case.

## Macro comparisons
Log1p(expected count / expected lineage Ma / 0.01); direct paired standardized response differences on identical cases. Composition using log((overlap+.5)/(disjoint+.5)) and .05 sensitivity. Compare within-island topographic fragmentation and inter-island gap separately, joint source-relative reproductive assurance, flower-visitor guild FD, moderation by assurance/FD of both geographic variables and the fragmentation triple interaction. v173 full hierarchical controls, source effort, environmental heterogeneity, equal region weights, genus FE and joint spatial block/genus clustered uncertainty. Alternative gain/loss, uncertain absences, full-tree, direct local network, focal vs nonfocal, FS-only, alternative terrain and remote sensitivity. Same-species BM and OU(10 Ma) rate contrasts on the v172 matched carrier, not a direct test of causal adaptation or OU-optimum interpretation. Smaller joint niche panels remain exploratory.

## Independent observed distributions
For fixed native-genus induced trees, count terminal sister tips for which both species are recorded in the region. Compare overlap and strict single-island proportion without any inferred ancestral range. These are sisters within the induced **sampled** tree, not necessarily globally closest relatives; sampled current range overlap is not historical sympatric speciation. Compare all ages and recent pairs (patristic branch sum <=10 Ma, approximately 5 Ma for contemporaneous tips). Retain age and number of pairs. Measured species niche rates are also contrasted on actual terminal sister pairs, requiring both tips' original records, without pruning by trait availability to create artificial sisters. For each pair, BM contrast uses squared standardized niche difference divided by patristic distance; stationary OU uses (1-exp(-alpha*d))/alpha with alpha=log(2)/10. Models with region and genus effects compare disjoint vs overlap; age, and in moderation panels nonfocal reproductive context and visit guild FD. Equal-region weights and two-way genus/block clustered errors; repeated sister pairs nested in genus, low disjoint support reported explicitly.

## Replay
Private inputs are not included in this repository. Run owner-side:
```bash
g++ -std=c++17 -O3 analysis/b_own_db_radiation_v174/partition.cpp -o /tmp/b174_partition
python analysis/b_own_db_radiation_v174/replay.py --private private_inputs --exe /tmp/b174_partition
python analysis/b_own_db_radiation_v174/observed.py --private private_inputs
OPENBLAS_NUM_THREADS=1 python analysis/b_own_db_radiation_v174/fit.py --private private_inputs --output /tmp/b174_fit.json
OPENBLAS_NUM_THREADS=1 python analysis/b_own_db_radiation_v174/fit_observed.py --private private_inputs --base /tmp/b174_fit.json --output /tmp/b174_full.json
python analysis/b_own_db_radiation_v174/pair_niches.py --private private_inputs
OPENBLAS_NUM_THREADS=1 python analysis/b_own_db_radiation_v174/fit_pairs.py --private private_inputs --base /tmp/b174_full.json --output /tmp/b174_final.json
```
The Actions workflow verifies the C++ estimator against exhaustive independent joint histories, verifies synthetic observed endpoint labels, checks partition and source receipt identities and recalculates the anonymous nuisance-residualized macro normal equations, covariance, tests and Holm corrections. It does not independently access private owner records.

## Results (owner replay, 2026-12-30)
- All 45,547 fixed cases replayed (33,652 range, 4,701 climate/trait matched, 7,194 functional-only); all v172 count and likelihood/exposure identities maintained. At primary gain/loss, 96.0% and 95.8% of binary local branching endpoints overlap (250 and 500 km); strict single-ancestor/single-daughter same island is 45.1% and 42.9%; ancestral disjoint retention 0.6% and 0.8%. Fast-transition sensitivity drops 250 km overlap to 85.8%, slow raises it to 97.8%. These percentages are model-dependent, not a frequency estimate of sympatric speciation.
- Observed terminal sisters independently overlap 2,200/2,388 and 2,781/3,036; geography is recorded today. With region deduplicated combined assay context, fragmentation-by-assurance predicts reduced observed overlap at 500 km (beta=-.564, Holm p=.0067) but not 250 km. Fruit-set autofertility-only context does not replicate that association. The observed overlap pattern also does not simply track the reconstructed event partition.
- FS-only fragmentation-by-assurance contrast of overlap branching vs local gains is +.306 (Holm .0433) at 250 and +.396 (.0287) at 500. Neither FS interaction directly distinguishes overlap from disjoint branching at both scales; the composite assurance context weakens the relative branching signal. In 250 km, the combined rank modifies the association of inter-island gap with overlapping-minus-disjoint branching (+.202, Holm .0342), whereas FS alone has a different direction. Guild FD x fragmentation affects overlapping-minus-disjoint in 250 km FS (+.166, Holm .0043) but not 500. This is partial evidence of biotic modification, not a common causal path.
- Direct measured sister-pair climate carrier has 445/679 rows, of which only 16/25 disjoint; after fixed-effect support, 11/15 disjoint. Insufficient for direct climate-rate comparison. Height carrier 842/985, seed 724/753; adjusted direct height BM or OU no disjoint effect at either scale, and seed BM/OU no direct disjoint effect. FS-only 250 km disjoint x fragmentation contrast for seed mass rates is negative (BM -0.071, Holm .0199; OU -0.076, .0193), but 500 km moderation does not meet support. No general functional or climate decoupling evidenced. No null effect interpreted as equivalence. Direct support counts are pair-region rows and may repeat the same sister pair across regions.
- 180 panels; 120 fitted; 29 insufficient, 26 insufficient direct-pair support, 5 ill-conditioned. FS is fruit-set autofertility proxy and nonfocal regional measurement, not a directly measured focal lineage causal mechanism.
