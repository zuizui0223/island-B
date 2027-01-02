# v228 — Same-pair separation of climatic vs visitation-guild evolution
B only. A / main unchanged. Exact native plant, island, tree-tip and GBIF climate
intersection. The core paired analysis uses existing owner data, not a new
independent field survey; publicly requested archives are handled separately.

## Data and estimand
- 10,732 source-local named edges; 5,380 weighted original visitation edges
  (103 individual surveys). Morphotypes are restricted to their individual
  survey, and never equated between surveys. Quantitative and named panels
  overlap in literature and are not independent replications.
- Island-pooled existing named data provide 1,356 distinct eligible dated
  species-island pairs (44 islands, 19 archipelagos; 477 rows from six
  consensus-oceanic archipelagos), 661 congeners. Same-study data provide
  305 distinct species-island pair observations (18 islands, 13 archipelagos).
  Weighted individual-survey data have 27 distinct pairs, no consensus-oceanic
  pair after climate/tree and nonfocal-pool matching.
- Climate: four standardized GBIF occurrence-derived climate centroids, both
  absolute and relative to the actual island mean, with >=3 distinct climate
  cells per species-island profile; 500/1000 expansion sensitivity. Guild:
  squared Hellinger disparity between observed visitor-guild proportions;
  equal observed distinct-visitor weights or reported visit strengths.
- Pair contrasts / BM variance (2t), root-fixed OU contrast variance
  ((1-e^{-2\alpha t})/\alpha) with fixed half-life 10 Myr. These are
  single-contrast rate proxies, not a fitted evolutionary process per pair.
  Raw disparity with log age as predictor also tested. Native status from
  owner ledger and no ancestry inferred from present occurrence.
- Actual nonfocal interaction pool excludes both focal genera, degree >=1/2;
  FD is Gini-Simpson guild diversity; positive backup residual is observed
  plant-level alternative visitor availability above finite-pool null.
  Source-local named pool null accounts for observed visitor degrees and
  opportunity. No pollen deposition, gene flow or reproductive isolation is
  measured by these network data. Pooled studies can overstate local options.
- Analyze within island and between islands within same archipelago, using
  exact same species pairs for joint outcomes. Average duplicate source
  records, then genus(-pair) x island pair; balance geographic pairs.
  Block- and genus(-pair)-clustered intervals separately; common-archipelago
  scale interactions and within-archipelago fits. Genus-pair clusters may
  share genera; limited independent archipelagos warrants caution.

## Main observations (pooled, >=2 visitors per side, dated <=20 Myr,
consensus oceanic; GBOTB)
| scale/method | units / archipelagos | FD climate / guild | heterogeneity climate / guild |
|---|---:|---:|---:|
| within island BM | 34 / 6 | +0.05 / +0.33 | +0.12 / -0.21 |
| between island BM | 58 / 4 | -0.06 / +0.08 | +0.74 / +0.39 |
| within island BM, archipelago centered | 34 / 6 | -0.04 / +0.15 | +0.52 / +0.20 |
| between island BM, archipelago centered | 58 / 4 | -0.16 / -0.10 | +0.90 / +0.38 |
| between island OU10, archipelago centered | 58 / 4 | -0.18 / -0.08 | +0.93 / +0.35 |

The within-island FD coefficient for observed guild disparity is +0.33
(archipelago clustered 95% interval +0.07 to +0.58), versus +0.05 for climate.
The paired slope difference climate minus guild is -0.28 (-0.58 to +0.02);
after degree-preserving nonfocal opportunity adjustment, FD no longer predicts
guild excess (about -0.10). Hence the observed guild difference is compatible
with opportunity limitation, not evidence for extra adaptive specialization.
The within-archipelago climate minus guild heterogeneity slope is +0.32
(+0.05 to +0.59) within island and +0.53 (+0.46 to +0.59) between islands;
with raw age-adjusted disparities between islands +0.66 (+0.11 to +1.22).
Few clusters and pooled networks: ecological signal, not definitive causal
identification. Two tree distributions give identical fitted oceanic carrier
and values here; not two independent evolutionary estimates.
Scale x FD interaction remains weak on the common four archipelagos.
Flower, strict endemic, weighted observations and source-local oceanic
intersection remain underpowered for full joint model. Congener-only oceanic
degree2 fits likewise underpowered. Do not assert speciation or trait
evolution rate from these pair contrasts.

Complete raw pair and model tables stay encrypted in owner checkpoint.
Actions verifies selected anonymous sufficient moments, not reruns private joins.
Public source retrieval runs separately; a metadata/API hit does not count as
an integrated interaction.

## v228.1 — Recovered original brood-pollination matrices (new data)
Hembry et al. (2018), "Does biological intimacy shape ecological network
structure? A test using a brood pollination mutualism on continental and oceanic
islands", original CC0 data DOI 10.5061/dryad.1224pr2 (Zenodo 4978435).
Seven source island matrices actually downloaded, metadata-verified
plant synonyms and within-region moth identities. In the Society Islands moth
taxa are molecular clades, not formally identified species; Japanese moth names
are given by the source metadata. Not a census of all pollinators.
- Society Islands: 3 islands, 11 host-island profiles (10 host species),
  3 moth clades, 15 nonzero interactions, 85 recorded individuals in matrices.
  Between distinct plant species on different islands mean moth-clade squared
  Hellinger disparity 0.433 (38 comparisons); within islands 0.408 (16).
  Entire module has one broad moth guild, hence guild disparity exactly zero.
  Mean within-network host x moth mutual information 0.462 vs fixed-marginal
  null 0.060 (9,999 Monte Carlo random tables; p=0.0001).
- Ryukyu: 4 islands, 14 host-island profiles, 5 moth taxa, 16 positive links,
  70 recorded individuals. Between distinct hosts 0.931 (58), same host on
  different islands 0.120 (15); within islands 1.000 (18).
  These islands do not pass both oceanic-origin classifications; no pooling
  with true-oceanic inference.
- Owner integration: exact island and synonym matches 22 profiles / 26 positive
  links / 6 islands, 4 strictly endemic profiles. Huahine not in current owner
  crosswalk: retain separately, do not nearest-assign. Climate + dated tree
  overlap is three profiles from Ryukyu, none in Society; do not add this module
  to whole-community FD or claim it changes the v228 joint coefficients.
This is a useful resolution distinction: low broad-guild diversity does not
preclude highly partitioned interactions or host specialization within a guild.
The module was selected because it is brood pollination, so cannot establish a
global association with oceanic isolation. Conditional random-table simulations
control sampled host and moth marginals but not all sampling dependence.
Original matrices and statistical replay are public CC0; private owner matches
and source acquisition archive are saved in the sealed owner checkpoint.
