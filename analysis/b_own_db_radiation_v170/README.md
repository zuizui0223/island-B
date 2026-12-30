# v170 — Occupancy clade partitions and comparative niche dispersion

## Research question

Separate the *present-day phylogenetic composition* of island floras into
distinct occupied clusters and extra species within clusters, and ask how
climate opportunity, geographic isolation and reproductive/pollination
context relate to both. This is a step toward differentiating multiple
colonizations and island diversification, not an estimate of the historical
numbers of either process.

## Owner-side sources and definition

* Original Carruthers 2026 128,270-tip ungrafted dated molecular tree, with
  exact unique binomials; original 2018 GBOTB tree is a topology sensitivity.
  Exact source pins and upstream v160 acquisition receipts retained.
* Owner native and known-status ledger (425 islands; 150,531 known native
  records, 135,873 of known endemic status). All mapped native tips, including
  unresolved endemism, determine the occupancy partitions; only the mapped
  known-status roster contributes to matched response counts.
* A cluster is a maximal monophyletic subtree whose retained descendant tips
  are all recorded as native on the focal island. Unrecorded tips are
  treated as not recorded, not demonstrated absence. Count occupied clusters
  **within each island–genus group**, including singletons; a cross-genus
  cluster can contribute separately to each genus. Clustered surplus =
  recorded native species count minus number of occupied clusters.
  For strict endemic candidates require known endemic status and no native
  record on other ledger islands for every descendant tip. Strict surplus +
  endemic remainder = recorded endemic count. Singleton endemics may reflect
  anagenesis, missing sampling, extinction or dispersal; neither cluster
  number nor surplus identifies gains/branching histories.
* Repeat with a tree pruned to mapped native ledger species (permissive),
  and both trees pruned to the same exact shared global species pool before
  mapping local rosters. This tests unsampled-tip and topology sensitivity.
* Verified v167 GBIF/WorldClim centroid rosters (same tree tips, taxonomic
  status and 500-m uncertainty/cell criteria). Tag each centroid with the
  cluster determined using the *full* native ledger. Total climate
  pairwise squared disparity decomposed into within-cluster and
  between-cluster contributions with the same all-pair denominator.
  Relative disparity divides by the available island climate variance trace
  times two. Separately compare conditional within/between pair means on
  groups containing both pair classes, with mean patristic distance covariates.
  Climate disparity is realized occurrence-centroid differentiation, not
  experimentally measured niche or adaptation.
* Equal island weighted genus fixed effects and two-way (genus, spatial
  blocks) clustered SE. Direct paired standardized slopes with panel-Holm
  correction. Whole spatial folds use train-only scaling and genus
  intercepts. Composition conditional on total richness is descriptive,
  not a causal count process. No-LGM connection is a historical sensitivity,
  not equivalent to oceanic geological origin. Source-reproductive indices
  and partner guild diversity are nonfocal species projections, not
  measurements of realized local pollination.

## Scale and outcomes

425 island ledger, 22,447 exact tree-matched species and 101,616 known-status
species–island rows: 96,527 occupied island-genus clusters, 5,089 additional
within-cluster species. Permissive native-pool pruning changes surplus
to 9,462, demonstrating sensitivity to missing outside tips. Strict
single-island endemics: 708 clusters with at least two recognized tips
on 33 islands, including 295 with at least three tips on 19 islands.
Insufficient geographically broad strict-radiation sample to make an
unconditional global claim about in-situ speciation.

Shared 2018/2026 comparison: 74,102 exact matched species–island rows
(13,718 species). On the geography-intersected 46,883 keys, 45,160 have
identical unit counts and 46,796 identical strict surplus counts.

Full undated ledger geography model: 389 islands, 97,740 tree-matched
status-known rows and 4,049 endemic rows after repeated-genus gate.
Mainland isolation is more associated with endemic than native counts
(+.105, Holm .0429, held differential MSE gain on 4/5 folds). But its
contrasts for unit vs surplus and strict endemic surplus vs remainder
are not supported. Climate heterogeneity vs clustered surplus relative to
unit number: +.070 (Holm .132); positive on matched geographic support
243 islands (+.091, Holm .0372) and no-LGM land connection subset 257
islands (+.123, Holm .0162). With total richness controlled among
multi-species groups (358 islands), heterogeneity has positive association
with cluster surplus share (+.060, Holm .0289); also in the permissive
own-pool partition (+.054, Holm .00988) and no-LGM subset (+.087,
Holm .0154). However, the older-tree common roster (336 islands) weakens
this effect in both topologies (2026 +.025, 2018 +.026; Holm 1 each),
indicating sensitivity to the retained species pool rather than a clearly
resolved tree-topology effect. These remain associations
of occupancy-clade composition. Fruit-set assurance x mainland isolation
does not robustly differentiate units from surplus; no general biological
interaction effect established.

Climate carrier: 115 islands, 9,306 species–island observations, 925
within-cluster and 29,986 between-cluster pairs before repeated-genus gate.
449 groups on 63 islands have both pair classes. Equal-island descriptive
log1p conditional within-minus-between mean disparity = -.0453
(whole-block bootstrap interval -.0808,-.0157); mean patristic distances
5.98 versus 27.62 Ma. Within contribution fraction minus random
fixed-size partition expectation +.0220 (interval -.0028,+.0474).
Do not interpret the raw disparity contrast as faster or slower adaptation.

On the 95-island joint climate roster (7,977 matched species-island rows),
heterogeneity relates more strongly to absolute climate dispersion
than occupied clusters (-.740, Holm <.001) or clustered surplus
(-.598, Holm .00258). Between-cluster contribution responds more
strongly than within-cluster contribution (within minus between -.611,
Holm .000225, predictive gain on 5/5 held spatial folds). However, on the
57-island repeated-genus subset with BOTH pair classes, heterogeneity
relates to conditional pair means in both classes, without supported
differential association after adjustment for patristic distance.
The total contribution contrast is partly a property of pair allocation;
relative dispersion differences do not reproduce it. Thus evidence is
for an opportunity association, not greater niche evolution specifically
after arrival or specifically during in-situ radiation.

Functional comparisons use exact guild, plant height and seed mass
rosters separately; the absolute climate response is consistently stronger
than functional dispersion on geography-only support, but not all
biotic-matched outcomes reproduce. Do not claim the traits measure
full functional niches.

## Reproduction

Use owner-authorized private DB and existing v160/v161/v166/v167/v168 files:
```bash
python analysis/b_own_db_radiation_v170/partition.py --private PRIVATE
python analysis/b_own_db_radiation_v170/fit.py --private PRIVATE --output results.json
```
The CI tests a synthetic tree, count identities, and independently refits
anonymous pooled covariance/cross-product moments, including paired
contrasts and Holm correction. It does not receive or reconstruct
private species/island rows, rerun the joins, or rerun held predictions.
Local verification: 24/24 fitted panels, 1,634 coefficient/contrast checks.
No Article A/main changes.
