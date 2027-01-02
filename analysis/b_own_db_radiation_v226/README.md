# B v226 — functional replacement and observed visitor backup

B-only branch, A/v09 and main unchanged. Extends v225 with a mathematically
consistent comparison of named visitor turnover and turnover of observed
visitor functional groups; quantitative weights and actual measured traits.
A visit is not proof of effective pollination or transmission among islands.

## Design
For two positive normalized visitor portfolios, species TV is 1 minus the
sum of shared minimum weights; guild TV is 1 minus the sum of shared
minimum functional-group weights. Their nonnegative difference is the
mass of turnover that is compatible with replacement within guilds, an
exact decomposition, not a causal effect. The finite-pool independent
degree-fixed sampling null uses hypergeometric marginal counts for exact
expected guild minimum mass and expected common named visitor mass.
Source-local networks exclude both focal genera. Pooled congener
networks exclude the entire focal genus. Same-species geographical pairs
are separate controls. All profiles require >=2 named visitors for focal
pairs; no unobserved links assigned absence. Equal island-pair and
archipelago weighting; same-study community comparisons are additionally
averaged over studies.

Distinguish guild-level mass compensation from **observed backup**.
For each plant with d recorded visitor taxa and k in a guild, conditional
on loss of one randomly selected named visitor, the probability that
at least one other recorded visitor in its guild survives independent
50% loss is sum_g [k/d * (1 - 0.5^(k-1))]. Its finite-pool expectation
holds each plant degree fixed, sampling from the nonfocal pool; the
residual measures concentration of observed alternatives beyond expected
from available guild counts and degree. Singleton plant profiles have zero
backup. For macro rate predictors average across nonfocal plants, NOT
the focal evolutionary lineage. Survey-local context first averages
studies within each island (no pooling visitor identities across
studies), then islands. Compare pooled vs source-local, 500 vs 1000 GBIF
centroid gates, both trees, BM and fixed OU10. Arch-scale predictor
averages eligible local island networks rather than merging visitors
from separate islands. The species branching-density endpoint is the
number of sampled strict-endemic tip branching nodes per tree length,
NOT a true birth–death or observed speciation rate. Flower rate is
pair disparity per patristic time; BM/OU rates apply to climate and
visitation guild data only.

## Results
- 292 congener pair incidences and 155 within-species cross-island
  incidences, 10,173 dated source-local community incidences, 55 studies,
  29 islands, 17 archipelagos. On consensus oceanic islands, within
  congeners (29, 7 archipelagos), named TV .676, guild TV .282, mass
  compatible with substitution .394. Between congeners (78, four
  archipelagos) .884/.366/.518; same plant species between islands
  (85, six archipelagos) .808/.345/.463. These sets differ and cannot
  be treated as a controlled within–between contrast.
- Observed within-congener backup context (consensus oceanic) .321 vs
  .269 expected, difference +.052 [archipelago 95% interval .010,.093].
  All origins: within +.049 [.032,.066]; between +.043 [.025,.062].
  Source-local all-origin community context +.021 [.001,.040];
  oceanic-only +.025 [-.009,.059]. The observed replacement mass itself
  is consistent with opportunity null in congener panels; community
  within-island oceanic excess -.093 [-.169,-.018]. Greater shared
  identity than random can reduce replacement residual, so do not equate
  negative excess with absence of backup.
- Original strength-weighted independent survey panels (2,275 within
  incidences, six archipelagos): named TV .746, guild TV .423,
  replacement-compatible mass .322 vs .268 with equal visitor weights.
  Source-local morphospecies sensitivity 2,761 incidences: .292 vs .287.
  This uses available original frequencies/counts, not effective visits.
  Cross-island quantitative data remain very sparse.
- Macro rate context across both trees/gates and pooled/source-local
  eligible nonfocal networks: 16,124 panel × context incidences (not
  independent lineages), 1,415 distinct scale×unit×genus contexts.
  Within-archipelago pooled oceanic flower panel at 1000 gate (69
  genus-island units, 19 islands, seven archipelagos) backup-excess
  association standardized beta +.541 [.316,.767] for sampled strict
  branching density, +.093 [-.152,.338] for flower disparity/time;
  direct contrast +.448 [.129,.767] across archipelago clusters, but
  genus-cluster interval [-.138,1.034]. Both trees give the same carrier
  result. Not confirmed by the reduced 500 gate, 61 units and broader
  common-climate panel (94 units); survey-local common flower carrier
  only 24 units/5 archipelagos, no full model. At all-origin arch scale,
  pooled 1000-gate flower contrast +.328 [.141,.515], 500 gate -.042
  [-.193,.108], source-local 1000 gate -.026 [-.319,.266]. Thus not a
  general positive causal effect on species diversification. Ecological
  retention/backup is established as an observed property, whereas
  diversification linkage is sampling-context dependent.

## Measured trait extension
AVONET original Figshare 16586228, DOI 10.1111/ele.13898, use BirdLife
sheet, no inferred rows, no eBird data. 10,141 directly measured species
summaries, 68 exact named bird visitor matches, 366 ledger links.
Kendall et al. Pollimetry Zenodo 1313905: original specimen dataset
4,438 rows. Exact name/genus-consistent positive measurements:
3,807 bee specimens, 352 taxa; 315 hoverfly specimens, 91 taxa.
61 bee taxa/1,231 observed links and 46 hoverfly taxa/750 observed
links match. Prior direct bee ITD, tongue lengths and hoverfly/hawkmoth
mouthpart measurements remain separate axes. No imputed traits.
Measured substitution metric: after subtracting exact shared visitor
mass on the same measured visitor subset, maximize matched residual mass
within an absolute log ratio log(1.5), 1.25× and 2× sensitivities.
Both endpoints >=2 measured taxa, >=50% recorded taxa covered in the
relevant group. Permute actual measured traits among the observed
union 128 times, holding named identities and degrees exactly. This is
a morphology-compatibility bound, not actual function/effectiveness.
Hand-wing index is morphology, not realized pollen or flight distance.
5,576 trait-axis × pair-incidences, 573 consensus oceanic; axes and pairs
repeat. Bird culmen study-local oceanic within average fraction of
measured identity turnover that can be matched at 1.5× .851 (57 rows,
2 archipelagos; broad interval), between .766 (49 rows, one archipelago).
Bill width/depth narrower compatibility, not all birds equivalent.
Bee ITD all-origin direct within .660 (34 rows, five archipelagos);
trait-similarity excess relative to permutation -.023 [-.060,.015].
No broad oceanic trait confirmation or direct pollen-flow claim.

Acquisition 53254354960 initially failed (metadata key, download size
gate); corrected 53254554443 successful, original bytes retained.
Conversion 53254813181 failed missing pandas; corrected 53254918530
converted all three original R data tables. Owner data never uploaded
to Actions; repository numerical replay uses anonymous model cross-
products and archipelago sums, plus synthetic/enumerated TV, null and
matching tests. Other sensitivity models remain in sealed owner data.
