# v169 — Terrain fragmentation versus climatic opportunity

## Question and design

Extend v168 without modifying Article A/main. Does nonfocal autonomous
reproductive assurance systematically modify species accumulation versus
niche dispersion as terrain becomes fragmented? Are climate heterogeneity
and habitat fragmentation distinct correlates?

Use the same owner DB and exact matched species per response. Primary 95
dated islands, 1,547 genus-island records, 7,977 species-island records;
expanded undated 97 islands/10,823 records, no tree prerequisite. Geography-only
undated support 115 islands/11,115 records, full status-known ledger 389
islands/129,835 records (14,490 endemic). Full-ledger joint projected biotic
support 243 islands/120,412 records. The undated and dated carriers overlap:
this is a coverage/roster check, not independent replication.

Geography: existing raster-derived probability that two same-elevation-band
cells on connected land belong to distinct patches (250-m bands, 8-neighbor
connections); compare 500-m and 250-m/4-neighbor definitions on identical rows.
This is a terrain proxy, not genetic connectivity. Existing WorldClim
polygon variation measures environmental heterogeneity. Available climate
dispersion O = twice the four-axis area-weighted variance trace; observed
between-species centroid dispersion D. Compare log(1+D), log(1+D/O),
exact log(D/O)=log(D)-log(O), and absolute dispersion conditional on log(O),
its square, and interactions. Also compare asinh-transformed raw and
finite-sample null excess D - O * mean(1/species cell count) in the
undated panel. The independent uniform cell-draw null is approximate,
not an ecological accessibility model. Opportunity-normalized dispersion
does not quantify selection.

Equal-island weighted fixed genus effects, two-way spatial/genus cluster
sandwich. Same controls as v168 plus explicit availability interaction
and relief in the conditioned models. Direct standardized paired contrasts,
Holm adjustment within each sensitivity panel, separately for component
slopes and contrasts. This differs from the wider v168 multiplicity family;
do not treat p-value changes as independent validation. Five whole-block
held-fold tests and leave-one-block sensitivity. Separate native and endemic
counts, BM/fixed OU and matched functional trait outcomes. Source assurance
is a rank of published experiments mapped to other native genera, not local
plant-level measurements. Documented pollinator guild diversity is a
projected context, not exhaustive realized local interactions.

## Results and interpretation

* In the exact primary support, assurance x 250-m fragmentation for native
  accumulation minus relative climate dispersion = -0.174 (panel-Holm
  p~0.00001; prior v168 broader-family p=0.000037); negative on all 42
  leave-one-block fits and improves held contrast MSE 4/5 folds (mean .105).
  But expanded undated contrast -0.120 (panel-Holm .232), only 2/5 held folds
  improved. 500-m result -0.073 (Holm 1); 250-m/4-neighbor -0.057 (Holm 1).
  Exact log opportunity decomposition points partly to denominator structure:
  the raw log-D slope is +.010 and log-O slope -.043 (individually uncertain);
  log-relative slope +.086. With exact opportunity as a covariate, raw
  log-scaled native accumulation minus raw log climate disparity = -.107
  (Holm .081), opportunity conditioned log(1+D) contrast -.179 (Holm .062).
  At 500-m conditioned contrast reverses sign (+.082); no stable general
  fragmentation-assurance mechanism. Endemic-only and dated-rate contrasts
  do not robustly reproduce the pattern.
* Climate heterogeneity is much more strongly associated with absolute
  climate dispersion than native accumulation in 95-island (-.660) and
  97-island (-.605) joint panels; both Holm p<.001. In the broader 115-island
  geographic set, contrast -.631 (Holm p<.001); remains negative -.578
  (Holm p=0.0000017) after absolute finite-cell null correction. For the
  relative-outcome contrast this is not reproduced. This supports climate
  opportunity association rather than enhanced relative niche packing.
* Dated 95-island split-density minus absolute climate BM -.444 and
  fixed OU -.548 (Holm .000405 and <.000001), not the relative-rate versions.
  Split density is not a net speciation estimate, nor are the sampled
  genus crown ages colonization times.
* Climate dispersion responds more strongly to heterogeneity than reported
  guild (67 islands, contrast +.566, Holm .00344) or plant height
  (72 islands, +.625, Holm .00000294). The same difference is supported for
  climate OU versus height OU (+.462, Holm .00376). Seed-mass contrast
  not robust. These are internally same-species but different trait rosters.
* In the complete 389-island status ledger, mainland isolation is more
  positively associated with endemic than all native counts (+.108, Holm
  .00638); heterogeneity contrast +.157 (Holm .0236); fragmentation
  contrast -.001 (Holm 1). Biotic-matched restriction attenuates inference
  (not evidence that biota explain the difference, because support changes).
  Original fruit-set autonomy x mainland isolation remains positive for
  endemic relative to native counts (+.074, 190 islands, Holm .0270),
  but the rank union is not significant. Do not conflate with observed
  speciation, gene flow or causal reproductive assurance.
* Main ecological implication: geographic isolation and climatic opportunity
  have different associations with taxonomic accumulation and climate
  dispersion, and climate/functional variation do not respond identically.
  The assurance-fragmentation interaction is exploratory/context and
  metric dependent, not the principal robust result. No claim of an
  established universal pollinator simplification mechanism.

## Reproduction and privacy

Owner-side:
```bash
OPENBLAS_NUM_THREADS=1 python analysis/b_own_db_radiation_v169/fit.py --private PRIVATE --output results.json
```
The owner DB and island/species keys are not exported. Aggregate regression
cross-products and whole-panel pooled cluster score covariance matrices
permit Actions to independently recompute slopes, direct paired contrasts,
uncertainty, Holm corrections, and exact log opportunity identities.
The private join and held-fold training itself are not executed by CI.
37/37 fitted panels, 3,809 coefficient/contrast/uncertainty checks, 11 exact
log identities verified locally. Source hashing and archived input lineage
retain the upstream v167/v168 evidence contract.
