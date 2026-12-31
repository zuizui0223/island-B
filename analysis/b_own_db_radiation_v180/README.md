# B v180 — Realized local pollinator guild filtering and within-species turnover

Continuation of v179 from the fixed owner native flora ledger and sister-pair roster. No changes to Article A or main.

## Original record recovery

Re-examine the original Parra/Fontaine archive, Zenodo 6630184 (`fontaine_metadata` already acquired in v165). Locate each of ten single-island aggregates from original study titles/locations (see recovery.json); the coordinate anchors only identify island polygons, never represent survey locations. The local archive rises from 48,419 to 51,581 distinct cited claims (+3,162), with +1,298 previously absent island × plant × visitor distinct links. All seven islands were already represented. Native exact-matched links rise 11,812 → 12,567; native plants 1,443 → 1,541 on 111 islands. No new island is added, and this is not acquisition of ten previously unknown datasets. Records remain visitation evidence, not proof of effective pollen delivery. Taxon and guild classification rules unchanged.

## Same-island, same-plant calibration

Anchor profiles use the v179 ≥10 distinct links, ≥2 native plants, ≥5 classified distinct visitors and ≥50% classified links, excluding the focal genus. Compare observed local data with global positive portfolios projected onto the **identical observed plant species on the identical islands**; compare with projection onto all recorded native plants on the same islands. For nonlocal sensitivity remove *every* globally recorded plant–visitor link present in any geographical local dataset, then rematch local and projection to the identical reduced plant support. This conservative removal is not a perfect independent study-level holdout. Equal weight of geographical (15-degree) blocks, averaging region–genus rows per genus within block, with t intervals based on block means; 250/500 definitions overlap.

| Region threshold | Local minus sampled projection alpha, 95% CI | Local minus sampled projection beta, 95% CI | Blocks |
|---|---:|---:|---:|
| 250 km | −0.183 [−0.314, −0.051] | +0.084 [−0.071, +0.239] | 7 |
| 500 km | −0.196 [−0.354, −0.038] | +0.099 [−0.085, +0.283] | 6 |

Alpha is lower in every block at both scales. Strict nonlocal projection also gives lower realized alpha (−0.130 [−0.212, −0.048]; −0.134 [−0.239, −0.029], 6/5 blocks), but this may reflect uneven observation, spatial or seasonal filtering and overinclusive pooled interactions, rather than an absolute loss of functions. Realized beta is greater in point estimates only; its uncertainty is wide. The two scales are overlapping descriptive sensitivities, not independent confirmatory analyses. The plant sampling beta contrast is much smaller (+0.004 at both thresholds); this does not establish causal filtering. Matched sister contexts encompass 435/598 pair-region rows, 290/481 informative rows. **Neither scale passes the predeclared eight-geographic-block gate for the adjusted sister-pair outcome model.** Do not substitute the local calibration difference for a verified regression of speciation.

## Within the same plant species

Compare native plants observed on multiple islands in the same complete-link region. With ≥2 distinct classified visitors and ≥50% classified per island, observed visitor identities overlap little: Jaccard dissimilarity 0.869 (250 km, 114 plant×island-pair rows, 50 plants, 26 islands, 7 blocks) and 0.875 (500 km, 215 rows, 60 plants, 31 islands, 7 blocks). This is recorded, not true absence, and can be inflated by incomplete sampling. The controlled null randomizes exclusive visitor identities between islands while fixing both visitor counts and the identities of shared visitors. Compute its exact expectation via hypergeometric moments, not a simulation approximation. Excess beta relative to the conditional null is −0.007 [−0.079,+0.064] and −0.002 [−0.085,+0.080]; restricting to ≥3 or ≥5 visitors yields no consistently positive excess. **Taxonomic partner turnover need not entail divergence in broad guild composition**, but the data do not prove functional equivalence, compensatory pollination, pollen flow, genetic isolation or reproductive success. Eight broad guilds are not continuous functional traits, and low precision means no claim of zero divergence.

Same-study sensitivity: retain only records under an identical study ID for both islands. At 250/500 km, 77/115 plant × island-pair × study records from 5 studies and 4 geographical blocks give observed identity turnover 0.758/0.759 and excess beta +0.032 [−0.083,+0.148] / +0.039 [−0.058,+0.135]. At ≥3 visitors, excess beta is −0.007 / +0.018, both uncertain. Thus the qualitative contrast is not solely due to combining unrelated publications, but the common-study panel is very limited.

## Biological implication

Global visitor pools smooth out spatially realized local functional composition. Prior v179's projected beta association with segregation relative to global recorded guild portfolio distances remains a hypothesis, not a demonstrated in situ mechanism. Local functional filtering and taxonomic replacement with possible functional continuity are a productive counterpart to the proposed pollinator-diversity × geography hypothesis. Distinguish site-level functional composition, plant-specific realized niches, reproductive capacity, and actual selfing; direct flower visitors alone cannot identify magic traits, gene flow, historical geographic speciation or adaptive radiation. The next expansion should specifically seek geographically independent multi-island replicated studies with comparable observation effort and pollen transfer measurements; not more projections of the same plants.

## Reproduction

Owner-side `recover.py`, `calibrate.py`, `same_study.py` use existing encrypted owner snapshots. Aggregate-only GitHub CI verifies synthetic exact conditional-null enumerations and aggregate block contrasts/intervals, not raw private data or source access. No species identities or derived pair data in Git.
