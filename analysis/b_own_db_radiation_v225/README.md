# B v225 — floral disparity, partner sharing, and quantitative interaction weights

Article B research branch only; A/v09 and main untouched. Following v224, ask whether
florally different related island plants use distinct observed visitor identities or
merely redistribute among functionally similar animals. Distinguish the congeneric
test from a wider community-level ecological check. Neither is a direct test of
pollen movement, reproductive isolation or a speciation rate.

## Data and comparison
- Original v224 eligible degree >=2, exact nonfocal opportunity-null congener carrier:
  137 within-island and 155 between-island incidences (16 and 9 archipelagos);
  geological-consensus oceanic 29 and 78 (7 and 4 archipelagos). v225 integrates
  the actual source-backed DB2 v17 trait maps: primary color and symmetry, plus
  form, tube depth class, flower size class and display. No genus imputation.
  Color/symmetry is primary (same two traits); mixed-axis floral_any and single
  axes are exploratory. Morphology with >=2 recorded axes is sparse.
- In a separate source-local broad community carrier, both plants have >=2 named
  visitors, both genera are omitted from the nonfocal pool, each endpoint's
  observed visitor degrees fixed in the finite-pool expectation (exact Hellinger
  and identity). 10,173 dated species-pair × survey incidences, 9,962 within and
  211 between, 55 studies, 29 islands, 17 archipelagos; 868 geological-consensus
  oceanic. 88 congeners, 255 <=20 Myr and 84 <=10 Myr. These are not independent
  evolutionary events. Study × island pair regression estimates trait contrast
  while adjusting log divergence age, degree and imbalance; aggregate survey
  slopes inside island-pairs and then across archipelagos, not pair-row N.
- New acquisition Actions 53252976427, all 123 weighted pollination networks in
  Web of Life catalogue returned edge and taxonomy files (the catalogue digest
  is identical to v155; NEW weight use, not 123 newly discovered studies).
  55 weighted networks exactly contained in eligible island polygons, 54 with
  named native matches across 5 islands: 2,258 survey × plant × visitor × guild
  records, 249 native plant species. Quitian et al. original counts (58 positive
  named matched links, 12 surveys on 2 eligible Bonin islands) and Teide original
  flower-visit counts (186 records, 4 surveys). Tropical Jefferys original
  standardized rates are separate to avoid WoL source duplication; 219 records
  in 8 surveys on 4 islands. 2,371 dated quantitative pair-incidences,
  2,300 within and 71 between, 15 congeners; 108 consensus oceanic.
  Additional sensitivity retains clearly distinguished local morphospecies
  codes within each survey only, no between-survey identity inference: 2,845
  dated within-survey pair-incidences, 22 congeners, 122 consensus oceanic.
  A reported interaction strength can be count or standardized rate; proportions
  are normalized per plant/survey and do NOT measure per-visit pollen delivery.
- Weighted shared mass is the sum of the minima of relative interaction
  strengths to shared visitor taxa, range 0-1. Same exact detected identities
  with equal weights provide the comparison. Between-island same-study
  profiles normalize inside survey first; no cross-source merging. WoL and
  separate independent originals are grouped separately from Jefferys.

## Results and ecological interpretation
- Primary congener color/symmetry: among 66 within-island incidences with
  different trait signatures, 57 share at least one named visitor (86.4%);
  among 60 between-island incidences, 40 share a visitor (66.7%).
  Equal-archipelago mean 0.850, 0.411 respectively (different represented
  archipelagos and species, NOT a controlled geographic contrast).
  Same trait signatures: 18/30 within and 17/29 between; these are
  descriptive frequencies, not evidence difference increases sharing.
- Within-island covariate-adjusted color/symmetry difference had standardized
  coefficients +0.053 [-0.359,0.465] for identity excess and -0.052
  [-0.418,0.315] for guild excess (archipelago-clustered).
  Broader mixed trait composite on variable coverage yields +0.461
  [0.131,0.791] for identity excess and -0.091 [-0.470,0.289] for guild
  excess; standardized direct difference +0.552 [0.036,1.068].
  Reduced model weaker; do not elevate this exploratory endpoint to a
  primary finding. Floral symmetry separately positive, but only four
  within-island and three between-island comparisons with different
  symmetry states; no broad claim. Color/symmetry × opportunity FD
  interaction for identity excess within +0.364 [-0.005,0.732];
  between guild excess -0.469 [-0.647,-0.292] (exploratory opposite direction).
  Thus no universal monotone positive coupling with FD.
- Whole community, same survey: 29 symmetry-informative survey/island
  estimates (9,135 pair-incidences, 11 archipelagos), mean slopes for
  identity excess -0.013 [-0.034,0.008], guild excess +0.001
  [-0.062,0.064]. Color/symmetry 15 surveys, 6 archipelagos, +0.020
  [-0.012,0.052] / -0.009 [-0.118,0.100]. The close-relative
  and oceanic-only subgroup lacks enough independent networks.
- Quantitative WOL + independent originals: among differing color/symmetry
  congener comparisons (9 incidences, 3 archipelagos), equal-archipelago
  mean shared interaction mass .281, against .278 with equal visitor
  weights; source-local morphospecies sensitivity 11 incidences .307
  vs .275. This indicates shared visitor identities are not necessarily
  merely occasional visitors, but the sample is small and not a global
  oceanic-only confirmation. Overall source-local community weight result
  .163 vs .180 (2,761 incidences; 6 archipelagos).
- The B hypothesis should distinguish alternative visitor taxa from genuinely
  distinct functional visitor channels. Evidence supports observed sharing
  despite floral divergence; not evidence that sharing causes speciation.
  Strict exclusive endemic congener comparison with both degree >=2 and
  opportunity null is only 12 incidences in one archipelago; seven with
  both primary floral traits. Keep this limitation alongside v221/v224
  geographic/climate results. Do not describe local visitor overlap as
  inter-island pollen or gene flow.

## Reproducibility
model225.py reads private v224/v216/v221 inputs and constructs community
carrier; weighted225.py builds normalized original-strength carrier from
acquisition and prior original files; --local is source-morphospecies
sensitivity. Anonymous model cross-products and archipelago-level sums
are replayed on Actions; raw owner DB remains private and is not
submitted to Actions. package225.py excludes small descriptive panels
(<3 archipelagos) from exported replay, retained in sealed owner checkpoint.
