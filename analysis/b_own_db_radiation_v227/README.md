# B v227 — autonomous fertility and ecological backup, across spatial scales

B-only analysis branch; no Article A/v09 or main changes. Uses the owner
species and network ledger, v226 nonfocal visitor context, dated v221 rate
carrier, v197 original Rodger/GloPL experiment archive, and v212 exact
species breeding experiments. No new genus imputation or fabricated links.

## Design and source treatment

- Rodger et al. 2021 (doi:10.1126/sciadv.abd3524): explicitly measured
  pollinator-excluded (auto) vs naturally pollinated fecundity. Keep fruit,
  seed/ovule, seeds/fruit, seeds/flower and seeds/plant separate when using
  raw values. Compare a signed contrast (natural − excluded)/max of both;
  both-zero treatment pair has undefined relative contrast and is omitted.
- Bennett et al. 2018 GloPL (doi:10.1038/sdata.2018.249): manual outcross
  pollen supplementation without bagging (Sup) and bagged manual outcross
  (Bagout), each compared to natural pollination. Bagout is **NOT**
  autonomous reproduction even where emasculation is marked no.
  Use signed (assisted − natural)/max; alternative endpoints and methods
  may repeat the same experimental unit, so never count as independent.
- Strict point within original EPSG:4326 island polygon; no proximity
  assignment; exact native species binomial match to own v216 roster.
  No inferred continental experiment as island experiment.
- Razanajatovo et al. 2016 (doi:10.1038/ncomms13313), and v212 expanded
  experimentally measured unassisted/hand-cross ratio (AF) maps. Same
  species estimates may come from other populations; do not conflate
  them with local realized contribution. Some underlying publications
  may overlap across compilations; no independent-study replication claim.
- Nonfocal AF context uses only measured species in observed native flora
  (or the observed visitor-network plant subset), excludes the focal
  genus, >=3 measured species and >=3 genera, equal genus weighting.
  Rate context averages only network-eligible islands; primary complete
  support requires AF data for all eligible islands. No missing values
  treated as zero. Actual backup from v226 holds recorded visitor degree
  fixed against nonfocal guild availability and subtracts null expected
  backup; not directly measured pollen delivery.
- Same exact phylogenetic rate/trait lineages, standardized paired
  outcomes. Climate BM and prespecified OU10, both tree carriers and
  climate coverage gates. Strict sampled-endemic branching density is
  NOT estimated demographic speciation or diversification rate. Flower
  color/symmetry difference per patristic time is not BM/OU.
- Within and between congener contrasts: use identical cluster/trait
  carrier, common archipelagos, and stricter common archipelago × genus;
  direct scale × AF × backup term with AF × backup centered product,
  lower-order terms, pool FD, divergence age, sampling degree, and distance.
  Coefficients standardized, not % changes. Cluster intervals by
  archipelago and genus separately; leave-one-archipelago point ranges.

## Results

356 native treatment comparisons (162 plant species, 26 islands,
19 archipelagos), 124 auto/open (67 species), 184 open pollen-addition
(96 species), 48 bagged hand-cross (31 species). Exact geometry before
native filter = 820 comparison rows; multiple methods/endpoints repeat
original experiments. 134 species in 14 islands, 10 archipelagos also
have eligible nonfocal visitor-network context (modes repeat).
Oceanic-only, assay/AF/backup overlap too sparse to estimate their joint
effect on realized fruit output. Raw fruit-set exclusion all-origin
(55 genus-island aggregated units, 17 islands, 15 archipelagos) means
excluded .169 vs natural .382; both-zero omitted. Not a causal macro
comparison of island networks.

Focal visited-plant AF matching: 90 species, 43 islands, 19 archipelagos.
Pooled expanded AF vs recorded named degree reduced model beta -.251
[-.476,-.026] archipelago, genus [-.415,-.087]; Raz -.277. For oceanic
survey-local reduced model -.601 [-1.126,-.075], 32 genus-island units,
13 islands, 7 archipelagos. However same-study within-network mean
correlation -.117 (11 networks, four archipelagos) uncertain; oceanic
only 5 networks from two archipelagos. Sampling effort and repeat
availability remain; not an estimate of actual partner loss.

Main spatially scale-dependent network result: all origins, 107
genus × pair units, 21 islands, 8 archipelagos, complete common arch
carrier. Three-way AF × excess-backup × between-island coefficient
for within-guild compensation-compatible mass +.359 [.065,.654],
genus [.120,.598], and taxonomic minus guild turnover +.338 [.057,.619],
genus [.106,.570]. Same arch × genus 77 units, 19 islands, 7 arches:
+.370 [.194,.547] for compensation. Raz-only source common arch:
+.525 [.068,.982]; seed-only +.343 [.164,.521]; fruit-only +.233
[-.230,.697]. Leaving any one archipelago out retains positive
compensation in expanded common arch [.253,.623] and Raz [.292,.707].
Thus greater co-occurrence of reproductive assurance and backup is
associated with greater compensation across islands, not necessarily
greater guild diversification. Flower disparity scale contrast
uncertain. Consensus oceanic-only common arch 15 units/3 archipelagos
insufficient. Associations describe contexts (nonfocal plants), not
proof of selfing within every focal pair, pollen flow, or cause.

Rate context: 89,718 repeated sensitivity panel incidence rows; 1,382
distinct scale × unit × genus contexts. All-origin pooled, 1000 gate,
GBOTB climate panel, 870 genus-island units, 37 islands, 17 arches:
AF × backup interaction for strict branching density +.110, climate
BM +.287, direct standardized contrast -.176 [-.311,-.041] arch and
[-.258,-.094] genus. OU10 -.178, both tree panels same carrier.
Consensus oceanic 75 units, 15 islands, six arches: contrast -.349
[-.585,-.113]. This is opposite to a simple preferential species
diversification prediction. Within-arch contrast attenuates (-.110
all-origin; -.113 oceanic, intervals cross zero). Raz-only and
network-only AF context change sign in some source-local fits. No robust
universal difference, no strong inference on guild diffusion from
sparse direct panel. Climate niche breadth/rate may be released by
reproductive assurance rather than species splits; hypothesis, not
causal finding. B retains v226's more general distinction between
identity turnover and functional turnover.

## Reproduction

Owner-only raw input analysis: model227.py, fit227.py, scale227.py;
requires prior v226, v224, v221, v216, v212, v207, v197 and geography
source data. No private data uploaded to Actions. package227.py exports
anonymous model cross-products and descriptive archipelago moments;
verify227.py replays coefficients, cluster intervals, paired contrasts,
and descriptive moments. test227.py checks signed treatment contrast,
scale invariance, and paired coefficient identity. All alternative
fit attempts and full results retained in private checkpoint.
