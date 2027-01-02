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
