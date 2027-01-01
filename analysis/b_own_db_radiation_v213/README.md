# Article B v213: measured visitation across islands
Article A v09 and island/main unchanged. New independent source integration and
fixed v208 same-archipelago cross-island congener panel. No claim of observed
reproductive isolation or causal pollinator-mediated speciation.

## Original sources
* GloBI curated bee–plant compilation, Sci Data 2026, DOI
  10.1038/s41597-026-06970-5, Zenodo 18303036. Full original raw downloaded by
  Action 53157443361, artifact 18408484124; 981,982 rows, 784,432 coordinates;
  MD5 a8e280aad62f2f6d99ff00f84ef30cd1 verified locally. First source script
  failed its coordinate projection after download because the fields are x/y
  and input is Latin-1; recovered intact raw in artifact. Updated acquisition
  recognizes x/y and preserves original field set and original file.
* EuPPollNet pinned upstream 54bcb8e, 623,476 interactions in 80 studies.
  Four-main-order networks (26 studies) are broad-scope; remaining targeted
  studies contribute bees only to restricted sensitivity. No inference of
  missing links from occurrence co-location. Species-rank, uncertain ID excluded
  for EU, positive records only. Curated GloBI accepts species-level plant and
  bee binomials, explicit visitsflowersof or pollinates, valid coordinates.
  Join unique exact GSHHG polygons and existing native ledger, no buffer/nearest
  or fuzzy synonym. Coordinates may nevertheless have source uncertainty.
* Baseline 20,489 unique island-plant-visitor links on 127 islands.
  EU broad-scope contributes 2,690 matched edges (10 islands), all already in
  baseline after exact deduplication. Restricted bee sources contribute 4,826
  matched unique links across 90 islands, including 347 novel links, 52 novel
  island-plant profiles and one previously unrepresented island. Bee-only
  additions DO NOT enter whole-pollinator functional composition/FD.
  Source overlap (especially curated GloBI versus GloBI baseline) is substantial.

## Results
Frozen v208 molecular/congener and geography carrier, same archipelago
cross-island comparisons only; control pool excludes focal genus. m1/m2/m3
minimum number of distinct observed partner identities at each endpoint.
Response-specific standardized effects on identical rows; equal island-pair
weight, genus and archipelago clustered intervals. All fits and failed
support gates retained; no inference from missing partners.

Across all island origins, distinct congeners m2, 150 pairs, 72 island-pair x
genus units, 31 island pairs, 38 genera, 8 archipelagos. With FD, nonfocal
partner richness, minimum degree, distance, climate cell support, fragmentation,
environment heterogeneity, area and outer gap, climate heterogeneity beta
+0.979 [0.507,1.452] (archipelago CI) for climate residual differentiation,
+0.068 [-0.763,0.900] for observed whole-guild composition divergence;
direct standardized difference guild minus climate -0.911 [-1.810,-0.012],
genus CI [-1.702,-0.120]. Leave-one-archipelago differences negative in 7/7
estimable fits (one support failure); m1 negative in 8/8. FD difference
-0.469 [-0.855,-0.083], negative in 7/7 estimable m2 leaveouts but sign
unstable at m1. Thus cross-island comparative evidence does not support a
general positive FD effect on guild divergence; geography and scale matter.
Do not conflate this cross-island comparison with v212 within-island results.

New restricted bee identity m2 increases distinct congener matched climate+FD
pairs from 88 to 97 (44 to 45 units; 5 archipelagos). Adjusted FD effect
-0.099 [-0.744,0.546] on bee Jaccard, +0.579 [-0.026,1.184] on climate;
difference -0.678 [-1.800,0.444]. Geometry and pool turnover corrected models
insufficient. No evidence of pollinator-mediated isolation from these panels.
Within oceanic islands: m2 whole-guild 64 distinct pairs, 29 units and
3 archipelagos; 12 strictly single-island endemic pairs (6 units, 1 archipelago);
bee-only 10 strictly endemic pairs (4 units, 1 archipelago); induced molecular
sister endpoint overlap zero at m2. Not a global oceanic-only test yet.
Same island-pair/genus conspecific versus distinct comparison is descriptive:
m2 whole-guild oceanic 19 units, 4 genera, 3 archipelagos, mean raw excess
distinct vs conspecific +0.083 in guild divergence, +0.007 in logged
residual climate distance. Different scales and small support preclude
comparison of effect magnitudes. m1/m3 show positive guild excess but
oceanic samples are small. Conspecifics are not ancestral counterfactuals.

## Reproduction and next action
Owner integration/pairs/leaveout requires existing private native ledger
and v208 carrier; do not upload raw coordinates or species identities.
GitHub Actions verifies all model aggregate moments, coefficients, paired
contrasts and cluster intervals; this is not remote replay of private joins.
Priority next: original multi-order field networks for oceanic strict endemic
congeners, with same-island focal and cross-island pairs, and verified sister
sets; do not pool bee-only records into whole-community FD. Article B main
conclusion remains v212 separation of drivers of strict endemic richness and
climate/visitor niche divergence on measured shared units, not a demonstrated
universal adaptive radiation mechanism.
