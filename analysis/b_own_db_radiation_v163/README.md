# v163 — reproductive assurance vs pollination-niche partition

Question: Do pollen availability, pollinator-independent reproduction and partition of
visitor functional guilds correspond differently to island plant lineage density,
observed climatic niche diffusion and functional-trait diffusion?

## Source provenance

* Bennett et al. (2018), GloPL, DOI 10.5061/dryad.dt437. Author's public
  repository `idiv-biodiversity/pollen-limitation-data-descriptor` commit
  `abbe193770981b2c61713e75a0f01e004bdded8e`, file `Output/GloPL.csv`
  SHA256 `264ca8c2237f126b3c209fcba039e19b291324ddf6e7a96992dc8235a55984de`.
  Complete 2,969 experiments, not just the studies in the original meta-analysis.
* Rodger et al. (2021), DOI 10.1126/sciadv.abd3524, full original Figshare
  dataset 10.6084/m9.figshare.14607882.v1 file 28041726, SHA256
  `38ffb9b6438e8e0f683c0f1504ff500c59603b641dcf6936e4e29f232bc66e6a`.
  1,528 rows, exact coordinates and measured excluded/open outcomes.
  CI acquisition run 52711848156 recovered and independently verified both complete original files.
* v161 GloBI full 24,577,183-row source scan, EuPPollNet, Web of Life,
  Noori et al. and Fontaine et al. retained as positive-incidence source links.
  Added original CC-BY EMLN60 and EMLN71 (Ecological-Complexity-Lab/emln commit
  e66e8702910728358e71f7814d01afd3c7b00c30; original DOI
  10.1098/rspb.2014.2925 and 10.1111/j.1461-0248.2009.01437.x).
  Only original, verified species-level names and positive links; coordinates must
  be inside exact GSHHG polygon, no nearest-island or island-name override.
  EMLN71 source coordinates did not intersect a candidate island and were not used
  as local records. The new link contribution is independently deduplicated.

## Definitions and frozen cohort

1. Natural reproductive adequacy = minus the published log response ratio of
   direct supplemental hand pollen / natural open outcome. Primary original
   meta-analysis-included records with strictly positive uncorrected means.
   Recalculated effect agrees with source. Do not treat bagged hand outcrossing
   as autonomous reproduction; include neither as evidence of autogamy.
   Explicit non-emasculated sensitivity.
2. Autonomous reproductive capacity = the source-selected fecundity outcome's
   pollinator exclusion / natural open ratio bounded to [0,1], matching
   1 - published pc.comb.r for all 1,504 denominator-positive records. The 24
   zero-open records are excluded, not assigned autonomous capacity. This is
   measured reproduction without visitors relative to open
   outcome, not the realized selfing rate, inbreeding depression or colonization
   success. Some source studies overlap GloPL, but treatment contrasts differ.
3. Visitor functional-guild portfolio separation = mean within-plant corrected
   collision probability minus mean between-plant collision probability.
   Binary documented visitor species only, guild assignments unambiguous per
   island. This estimates incidence portfolio separation, not visitation
   frequencies, pollination effectiveness, or reproductive isolation. Can be
   negative; no truncation. Nonfocal native flora excluding focal genus; >=5
   plants with >=2 classified visitors, >=20 classified links in those plants,
   >=2 genera, >=5 visitors and >=50% classified. Control pool guild diversity,
   documented links/plants/studies, classified fraction and mean log degree.
   Pollen/exclusion nonfocal averages give equal weight to species and equal
   weight to studies within species; >=3 measured species and >=2 genera.
4. Distinguish site measurements (same polygon and exact native species) from
   globally documented species projections (not island observations). Mixed
   panel has observed local network but projected pollen and exclusion metrics.
   No undocumented absence inferred.

Fixed v160.1 dated original Carruthers molecular tree; coordinate-only, height,
seed mass, SLA and reconstituted v162 reported pollination guild carrier.
Same exact species within each response panel; paired baseline/extended same
rows. BM and fixed OU half-life 10 Ma contrast diffusion, not reconstructed
ancestral local niche or net geographic speciation. Sampled splitting density
= (n-1)/sampled lineage exposure; endemic counts limited to matched tips.
Group-specific vegetation traits are proxies for functional niche; categorical
guild indicator-space diffusion is not transition rate.

Controls: island area, external/internal isolation, neighboring land area,
DEM relief/fragmentation, raster climate heterogeneity, climate axes,
latitude, pollinator environment, effort/coverage, genus FE and equal island
weight; two-way genus/spatial clustered uncertainty with blocked prediction.
Primary tests across all focal predictors' slopes and paired response contrasts in
joint coordinate and height designs, local and projected scopes (Holm);
secondary separate all joint seed, SLA, and reported guild rate tests (Holm).
Single-predictor models and explicit non-emasculated sensitivity retain their
nominal estimates and are exploratory. Fixed global minimum support, no
lowering for local panels. These are contemporary correlations, not direct
historical effects; projected associations may reflect flora composition and
sampling differences.

## Reproducibility and privacy

In the owner environment, source joins are performed by `assurance.py` with
the original previously frozen private carrier and source receipts. The guild
carrier is reconstructed by `guild_carrier.py`. The source acquisition workflow
retrieves GloPL and Rodger originals; the separate verification workflow
independently fits the public aggregate cross-products with exact coefficient
and contrast checks, tests matched support and Holm calculations.
Private plant/occurrence identities and private per-island rows are not pushed.
Thus CI acquisition and aggregate refit are reproducible; the full private join
was run owner-locally, not in CI. Only anonymous whole-panel moments are stored.

## Results (v163 frozen)

* GloPL: 1,858 selected direct-supplementation experiments (643 species), 161
  exact native-site experiments (83 species, 12 islands); documented species
  projections match 287 species across 341 native-ledger islands. Rodger:
  1,504 denominator-positive records, 95 exact native-site experiments
  (69 species, 22 islands), 268 measured species projected across 310 islands.
* Rate-panel observed native visitor links: 9,796 unique links (65 islands,
  1,251 plant and 2,273 visitor species), including 63 additional unique
  EMLN60 edges. Nonfocal support requires enough positive links and measured
  species: 21 islands for local partition, 6 for local supplementation, 5
  for local exclusion. All three overlap at only one island (73 candidate
  genus-island rows before the repeated-genus gate), so no actual-site joint
  global estimate. Local-network + projected assays reaches only 16 islands.
  Projected portfolio: 726,852 unique plant-visitor-island incidence edges,
  107 islands, 4,031 plants, 10,697 visitor species, NOT local observations.
* Primary full coordinate joint: 1,403 genus-island groups, 77 islands, 7,219
  species-island records, 237 endemic. Natural adequacy negatively associated
  with climatic BM contrast diffusion (standardized beta -0.142,
  95% CI -0.203 to -0.081, primary Holm p=0.00916); fixed OU10 does not
  retain adjustment. Endemic, splitting density and visitor partition
  coefficients do not survive same primary family correction.
* Secondary seed-mass complete same-species panel: 772 groups, 61 islands,
  3,781 species-island records, only 16 matched endemic. Autonomous capacity
  negatively associated with climatic BM (-0.105, adjusted p=1.90e-11)
  and OU10 (-0.155, adjusted p=8.94e-8); seed mass diffusion is not
  significantly associated. Paired sampled splitting density minus climatic
  OU10 beta +0.236 (CI +0.135 to +0.338, adjusted p=0.01265); splitting
  density minus availability-relative climatic OU10 +0.284
  (adjusted p=0.000331). These are differences in standardized associations,
  not evidence of accelerated speciation. The direction of the climatic
  slopes reproduces in the explicit non-emasculated sensitivity, but
  coordinate/height/guild cohorts do not reproduce the autonomous negative
  effect with adjustment. Visitor partition does not survive correction.
* The exploratory 34-island no-LGM-land-connection subset has negative
  natural adequacy–climate BM and OU slopes (nominal p~0.028);
  seed-mass subset only 23 islands, not estimable under global gate.
  No LGM land connection is not proof of oceanic geological origin.
* The 55-island reported guild joint panel and 60-island height panel have
  no adjusted focal effects. SLA lacks matched endemic variance and support.

Conclusion: the seed-complete cohort suggests differential associations of
pollinator-independent reproduction with climatic versus sampled lineage and
structural trait diffusion; evidence is not broadly robust across cohorts,
and the strict actual-site mechanism remains untested. No claim of adaptive
radiation, net diversification, or causal influence of current interactions.
B remains independent from A; no manuscript modification or merge.

Aggregate results are transported in byte chunks to avoid connector payload limits:
from results/, `cat assurance.json.gz.part-* > assurance.json.gz`, then
`sha256sum -c assurance.sha256`. Run `verify.py --results ...`.
Sensitivity: run `sensitivity.py` against owner-local cached contexts and
merge its aggregate results; run `secondary.py` to apply declared secondary Holm.
