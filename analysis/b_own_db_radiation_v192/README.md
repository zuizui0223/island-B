# B v192 — geographic divergence of distinct-island endemic congeners

Owner-side native/endemism carrier unchanged (51,881 native plant species; 425 islands).
Both focal species must be documented native, endemic, and known from exactly one
island in the fixed native carrier; their islands must differ. Congeners are NOT
automatically sister species; the sampled v176 sister roster is a separate subset.
Compare within 500 km, with 1000 km expansion; nonfocal observed visitor pools on
BOTH islands. Guild FD = one minus finite-sample Simpson same-guild probability,
excluding the focal genus. Also calculate between-island nonfocal guild turnover.
Plant response uses documented floral states or positive local recorded visitor
identity/guild Hellinger distances; missing data are never absence or zero.
Visitation annotations are not verified pollen transfer. Modern locality observations
do not demonstrate ancestral ranges, geographical speciation mode or magic traits.

## Current run, January 1 2027 (JST)
* v191 island-name acquisition: 54,418 named candidate claims; zero globally
  unambiguous exact island names after strict homonym exclusion; no new links.
* Recent (Sep 11–Dec 31 2026) iNaturalist source scan: 4,162 eligible species-level
  flower-visit claims, 428 exact island-polygon records, 79 distinct native links,
  47 additions across six islands, no new endemic focal species-island records.
  15,704 → 15,751 distinct native plant-visitor-island links.
* Fixed single-island endemic carrier 17,203 species, 138 islands, 2,514 genera.
  816 genera on >1 island; both-endpoint nonfocal pool carrier 5,264 species,
  36 islands. 1000 km: 19,585 congener pair rows, 49 geographic island pairs,
  275 genera, 12 geographic blocks, including 15 sampled sister pair rows.
  500 km: 9,556 rows, 32 geographic island pairs, 183 genera, 10 blocks.
* 1000 km: both flowers documented for color, 316 pairs (89 genus × island pair
  units from two 15° geographic blocks); both visitors documented ≥1 classified
  visitor, 26 pairs (13 units); ≥2 visitors each, 9 pairs (7 units).
  Only four pairs have both color and ≥1 visitor; none have color and ≥2 visitors.
  None of the 15 sampled sister pairs have both local visitor profiles.
* Exploratory unit-level color vs mean FD Pearson r=-0.070 (89 units, two blocks);
  visitor-guild Hellinger vs mean FD r=-0.606 (13 units, four blocks).
  These are descriptive, not reliable global effect estimates; they do not support
  a claim that high FD promotes divergence. No adjusted global model has adequate
  regional and outcome coverage; 0/192 fit attempts per baseline/refresh.
* Independent additional historical observation acquisition (36 public geographic
  windows), is still running; not counted until received, deduplicated and matched to own flora.
* **v192.1 published network refresh:** acquisition complete. Canary empirical raw-derived
  source data (five islands, 12 sites; 844 actual bipartite links, not null/randomized
  layers), 576 site links with binomial names, 413 island links, 339 own-native links;
  87 new native positive links including 3 endemic species-island rows. Five Dryad
  dataset metadata records were retrieved but file downloads returned authorization
  errors, so no unreceived data were counted. Combined native links 15,838 (+134),
  single-island endemic links 499 (+2), recorded endemic species 121 (+1), 18 islands.
  Focal pair counts unchanged. Updated color correlation -0.066; guild dissimilarity
  correlation -0.605. This remains an exploratory and geographically sparse result.

The owner-side code runs on the private DB. CI replays only aggregate statistics
and source receipts; no private species pairs, coordinates, taxon keys, or
decryption keys are committed. See results and verify.py.
