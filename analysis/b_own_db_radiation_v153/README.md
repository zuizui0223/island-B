# B v153 — integrated actual interaction documentation, geography and same-species niche comparison

## Original empirical inputs and exact overlap

v151 [run 52545767983](https://github.com/zuizui0223/island-B/actions/runs/52545767983) finished full SHA-verified GloBI scan: 24,577,183 original rows; 276,030 unique cited positive georeferenced claims (263,738 flower visits, 12,292 pollination assertions). 30,863 claims exactly inside 315 island polygons. Source coordinates are not verified field survey locations. The 252,770 reference keys include individual occurrence citations/URLs and do not establish independent publications. v152 original EuPPollNet and WOL source archives were independently authenticated; use their positive species-level records, not plant-side proxies.

Cross-source aggregation: one exact island × plant species × animal visitor species positive edge regardless of repeats, coordinates, source or study. Source-specific raw claims and overlap recorded separately; no unobserved links assigned zero. Unresolvable conflicting plant-genus annotations excluded, conflicting guild classification set unknown. No claim of cross-aggregator independence.

| Source union | Distinct classified and unclassified links | Islands | Plant species × island |
|---|---:|---:|---:|
| EuPPollNet | 5,041 | 13 | 763 |
| Web of Life | 5,920 | 18 | 964 |
| GloBI | 15,332 | 315 | 4,767 |
| Three sources | 25,098 | 317 | 5,969 |
| omit largest GloBI provider and every represented reference | 15,039 | 56 | 2,332 |

The raw exact pairwise edge intersections are 52 (EU/WOL), 771 (EU/GloBI), 387 (WOL/GloBI); not additive due three-way overlap and taxonomic ambiguity filters. Largest GloBI source archive accounts for 76.24% of the deduplicated provider-study-island-taxon keys; archive omission removes a large geographical component. Source study-balanced v151 has only four islands after model support gates. Source matched same-site v152 has inadequate coverage; GloBI citation-locality isn't a formal shared field survey.

## Results: own documented status and matched species

Full own documented status count bridge (same actual geographic driver blocks, within-genus standardization, nonfocal plant guild proxies, complete raster and effort controls): 60,721 island-genus rows/327 islands, or 8,443/299 with >=3 known native congeners. Standardized endemic count slopes in the latter sample: nearest island gap +.132 (nominal p=.0051), climate heterogeneity +.236 (p=.0002), mainland gap +.020 (p=.653); relative fractions conditioned on native richness +.124 and +.208, respectively. Remote >=300 km subset 2,857/153: mainland gap +.161 (p=.0066), nearest island +.084 (p=.025), heterogeneity +.120 (p=.184). Counts are documented endemism, not inferred in situ speciation or divergence rates. Broad sample has complete geography only; not the entire 4,505 floristic-island frame. In full status model using nonfocal actual source union only 15,852 rows/56 islands (3 congeners 3,162/56): entropy's endemic count slopes -.025 (p=.427) and -.045 (p=.352).

Main actual source-context models: remove entire focal plant genus from the union, calculate entropy of positive classified nonfocal visitor guild links, require >=10 classified links, >=50% classification, >=2 other genera and >=5 visitor taxa. Adjust for number of unique source links, plants and classified coverage; retain all earlier area, external/internal isolation, actual raster relief/fragmentation, environmental heterogeneity and biotic proxy controls. No source keys counted as replicates. Same support for baseline/extended models.

| Full matched model | Rows | Islands | Endemic species-island rows |
|---|---:|---:|---:|
| Coordinate/status ≥3 congeners | 1,129 | 42 | 395 |
| Coordinate/status ≥2 congeners | 2,406 | 51 | 546 |
| Reported pollination guild ≥3 congeners | 561 | 36 | 52 |
| Strict pollination guild ≥3 congeners | 364 | 35 | 48 |

Coordinate-status >=3, standardized slopes:
- Mainland gap: endemic +.251, raw climate -.036, availability-adjusted climate -.038. Direct endemic minus raw difference +.287 (within-panel Holm p=.00011). Added mainland isolation lowers held spatial-block endemic prediction error in all 4 evaluable folds (+.681 mean standardized island-equal MSE gain), not raw/excess (1/4 and 2/4 positive).
- Raw climate heterogeneity +.652 vs excess -.159; direct difference +.810, within-panel adjusted p<.001. Climate heterogeneity improves raw climate prediction 4/4 folds. This distinguishes availability from environmental partitioning.
- Relief +.338 on excess climate (nominal p=.00332) vs raw +.135, endemic +.100, but fragmentation coefficient is small/negative and sensitivity is not uniformly supported. Terrain block improves excess climate held prediction 4/4, endemic 0/4; not proof of gene-flow barriers.
- Visitor entropy endemic -.202 (p=.105), raw -.007 (p=.881), excess +.101 (p=.0603). Although positive excess slope on GloBI-only >=2 congeners +.142 (whole planned slope-family Holm=.0308), the combined-source estimate +.103 has Holm=.3166. Largest-provider removal gives only 17 islands for primary coordinate fit; direct interaction association not independently confirmed. The source-union entropy improves held endemic prediction 4/4 but not climate responses; no robust inference of mechanism.

Reported pollination matched >=3: absolute climate heterogeneity +.662 and excess -.093, endemic +.765, guild disparity +.148; direct raw minus excess +.756 (within-panel Holm=.0134). Independent ΔR² by driver is recorded in `all_union.json.gz`; environmental heterogeneity .0633 endemic / .0429 raw / .00079 excess / .00429 guild; observed visitor entropy .00208 / .000052 / .000319 / .00205. Guild effect of entropy -.136 (p=.343); strict +.183 (p=.307). This is not evidence that observed visitor composition drives reproductive functional divergence. The full vs matched count bridge separately compares full documented count and matched count on exactly the same island-genus rows; it is not a between-sample causal comparison.

## Actual visitor niche response

Positive island-link union permits all documented same-island congeners with >=2 classified visitor species each, even across different studies/sites. Two-congener coordinate carrier includes 231 species-island rows, six endemic, 229 pairs across 89 island-genus groups/14 islands. Mean visitor Sørensen .7763, uniform documented island pool excess -.3473, guild JS .4959; geographic model after covariate/repeat-genus gate 40 rows/11 islands, insufficient, NOT a null effect. Three-congener 121 species-island rows, three endemic, 174 pairs/34 groups/8 islands. Co-survey v152 is a separate more rigorous source-specific check, not pooled. These are documentary occurrence links, not frequency, biological absence or pollination effectiveness. Functional trait disparity and realized visitor niche are separate estimands.

## Reproducibility

Protected row-level data owner-local only; exact source pins, provenance counts, aggregate fits and whole-panel cross-products only are committed. `match_globi_compact.py` verifies encrypted original artifact and matches exact coordinates in two passes without writing full clear source. `integrate.py` main union and source/provider sensitivity; `count_bridge.py` complete documented counts and same-carrier bridge. `verify.py` independently refits five anonymous whole-panel cross-product models and checks 3,354 paired/coefficient identities; held-block/repeated-cluster estimates themselves remain protected owner-local. Source-specific v151 and v152 support checks are included in Actions. A and main untouched.
