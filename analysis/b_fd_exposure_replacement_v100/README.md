# v100: exposure × functional substitutability, all-family and Fabaceae-specific island response
2026-12-27, prospective branch off v99 (2044923c4416a8bf1d4a5f076da76a6db43f3b5d). Exploratory; no change to submitted/frozen manuscript or FD repository.

## Source reconciliation
- fd PR #179, all_family_loss_results_20261226.md: executed 51880385729, 919ce4aaea26d0e43d3e09b9fabef1bbb1e23487. 496 European webs, 55 families, 312 species, 1,669 plant-web units, 1,542 conservative units. On 262 mixed webs/14 source groups, bilateral minus radial difference in excess uncovered (large-first 50% minus equal-count random) 0.31631 = 0.30465 local-count reference contribution + 0.01165 identity residual (rounding). No Bombus: .25547=.25917−.00370; no four: .23940=.23130+.00809. The reference includes baseline visitor ITD geometry, not merely exposure. Identity residual is not an independent pre-shock redundancy predictor. Excluding Fabaceae changes the paired web support, so attenuation alone is not a Fabaceae-specific effect.
- three_family_convergence_results_20261226.md: executed 51881480251, 90c889a2f7910d7f0afa1afea53a2b48df83577f. All-visitor Fabaceae/Lamiaceae/Boraginaceae excess contrasts .407/.294/.287; no4 .365/.085/.196, nominal bee phylogenetic null p .005/.285/.245. Robustness mainly Fabaceae; only 9 all-family common webs. No independent flower-opening force effect; different genus compositions can produce similar coarse patterns. This is overlapping FD evidence, not independent validation.
- B v86 executed 51953611171: Europe size_all had 142 exact tree species, 21 with dispersal mode + direct autonomous capacity, 5 Fabaceae among the distance+auto 23. All-mode distance-adjusted Fabaceae minus other redundancy × isolation slope −.00710 [−.03186,.01766]. No supported direct-selfing-specific contrast. v98.3 tropical local panels lacked paired support at original endpoint, Marshall returned HTTP403 before island inference. v99 tests degree-matched alternative same-plant replacement in tropical datasets, not island population inference. The present model is temperate; no European metric is relabelled tropical and no supply-side occurrence inferred. Do not interpret absence of source coverage as a biological result.

## Separate estimands
Replay exact FD 50% shock on conservative fixed web/plant support and assert reported contrasts. E = observed plant visitor fraction removed by largest-first minus equal network-count random removal (extra_lost). R = fraction of original distinct observed visitors having at least one other observed bee within ±0.25 log2 ITD **before removal**. R is not the local-count reference and E does not use the uncovered-distance criterion. Singleton rosters have R=0; control degree and singleton fraction. Sensitivity: require >=2 remaining visitor identities after the four pre-exclusions on the same set of web/plant pairs for all modes. Retain identity/local-reference/total as audit only; never simultaneously regress total on its deterministic components. R measures morphological opportunity, not successful visits, pollen deposition, force, or recolonization. Source-equal means after equal plant-web weighting; min 3 webs and 2 source groups per species. Pinned plant-tip Brownian shared-branch covariance, WCVP exact or unique accepted name, conflicting matches removed. Different sources can measure the same plant more than once; source omission uncertainty is explicit.

## Model
Reuse B-v86 stage1: native-record indicator vs standardized log10(1+mainland distance), log area, flora richness, environmental PCs and WGSRPD region fixed effects, within regions where species recorded; at least 20 candidate islands, 3 presences, 10 nonrecords, >=2 spatial blocks of presence. It is a regional **recording** slope, not detection-corrected occupancy or true dispersal/establishment probability. Europe primary (35–60 N, −30–45 E), overlapping northern-midlatitude sensitivity (not independent replication).
Stage2 PGLS on species-specific isolation slopes. Same complete case taxa for nested models:
- Controls: Fabaceae intercept, degree, singleton fraction if varying, symmetry, dispersal distance (FloraVeg natural 1–6; mode alternative).
- E, R, E+R, E+R+E:R. Positive E:R is buffering of a negative exposure association; common effects estimated across all families and independently with Fabaceae excluded.
- Add F:E, F:R, F:E:R with F=Fabaceae. Non-Fabaceae, Fabaceae (common+interaction), direct difference reported with CIs; no between-model significance comparison. Bilateral-only sensitivity controls broad floral symmetry, not biomechanics. No claim at unsupported joint covariate combinations.
- Direct autonomous selfing and continuous AF fruit/seed measures are distinct complete-case panels. Include A and optionally E:A for independent reproductive insurance; SC/mating proxy panels separately labelled. Compare adjustment on identical taxa. No imputed genus/family traits. PC (exclusion/open) not selfing.
- PGLS fixed lambda .5 primary, 0/.9 sensitivity. Group support, exact covariance, rank/df and conditioning gates. Direct Fabaceae interaction requires >=12 Fab species/5 genera, >=12 other species/6 genera/3 families, E/R variation and range overlap. Full selfing contrasts require variation in both groups. No fit if support fails. Nominal nested tests exploratory, not confirmatory multiple testing.
- Leave-one-plant-genus/non-Fab family sensitivity, held-genus MSE on identical valid folds, stage1 leave-spatial-block and FD leave-source jackknife (primary all-mode; fixed scaling and species). Source omission support relaxed to 2 webs/1 source only for diagnostic jackknife; no biological inference from partial jackknife. If zero valid or incomplete folds, report counts and do not call generalization. Fixed effects and PGLS do not eliminate every source of confounding.
- Outputs aggregate-only FD_AUDIT.json and DECISION.json, with support, source failures, null/positive fits and validation diagnostics. Raw occurrence, taxon traits, per-species FD/intermediate scores stay in runner. No journal/rights actions.

Expected directions if ecology supports transfer: E negative; R positive and E:R positive; if strong Fabaceae-specific penalty or buffer, a direct family interaction differs from zero. A supported common model must survive non-Fabaceae and held-group evaluation; a specific effect requires direct contrast and robust support. An unsupported selfing panel cannot be replaced by a more optimistic unadjusted panel.

### Latest v99 receipt
Run 52038797637 completed successfully on 2026-12-27. Primary complete-coverage same recorded/measured degree (FD ITD ±0.25): WOL and KiLi no matched strata; Atlantic 5 references, 12 sites, 12 strata, 9 Fabaceae species and 21 other species across 13 families. Gap contrast Fabaceae minus other +0.060, positive in 40% of references, below v99 inference support gate. No positively supported source. This does not replicate the European Fabaceae vulnerability or contradict it on matched statistical support.

## v100.1 recovery and conditional-effect validation (2026-12-27)
Initial run 52039682779 passed synthetic tests, then failed before FD data processing because EuPPollNet raw returned HTTP 503 (Backend.max_conn reached). No biological fit or negative finding exists for that run. Use sparse checkout of original publisher tag v1.3.0, accept the two exact files only after checking the original pinned SHA256 and/or Git blob, and retain FD's own downstream verification; retry transient public HTTP failures and use the same GitHub ref/path alternative. Aggregate source-recovery receipt is retained even on failure. No changes to original FD commit or support gates.

Add explicit reduced/full conditional tests: replacement-only vs additive (E conditional on R), exposure-only vs additive (R conditional on E); both reduced models vs common interaction, and additive vs interaction. Fabaceae additive family interactions are estimated separately from the three-way buffering contrast with the same conservative group/overlap gate. Direct nested tests for FE and FR, plus full family-specific interaction and E:A changes. Pairwise held-genus errors use the same valid folds for each comparison and report coverage. An additional all-family fixed-intercept sensitivity (with PGLS and the same controls) tests whether shared association survives differences between family baselines; rank/DF stops are explicit. Tests are exploratory; no change to complete-case or direct-autonomous-selfing criteria. Model results must not claim full control where selfing panels stop.

### v100.2: measured exclusion expansion (2026-12-27)

Prior v86 direct-autonomous and dispersal-distance support was thin (21 complete
cases in the European tree-matched panel). v100.1 completed successfully,
but the fixed panel contained 81 distance-adjusted taxa (20 Fabaceae), only
13 distance + direct autonomous-selfing taxa (5 Fabaceae), and zero
quantitative AF taxa because the workbook download failed. Do not relax support gates or
interpret a stopped fit as a null effect.

* Recover the identical Razanajatovo et al. (2016, DOI 10.1038/ncomms13313)
  workbook from public PMC, Europe PMC, or publisher routes only when the
  pre-registered SHA256 matches. The 2018 re-publication is not new evidence.
* New wild literature: 17 species, two studies, original treatment means and N
  transcribed from DOI 10.1093/aobpla/ply068 Table 1 and DOI 10.1002/ece3.6884
  Table 3. Seed per flower, plant and fruit remain distinct. A seed-per-fruit
  endpoint is conditional on fruit set and is excluded from binary capability.
  Open vs supplemented controls are distinct. No claim of genetically proven
  self-fertilization from visitor exclusion (wind pollen/apomixis possible).
* experimental_af_any is a binary positive AF measure, not a replacement
  for quantitative AF. experimental_exclusion_any is a broader positive
  reproduction under exclusion indicator, combining AF and wild studies only;
  conflicting evidence is set missing. auto_plus_experimental additionally
  includes the resolved direct trait ledger and is a broader sensitivity.
* Rodger et al. 2021 1-PC (reported exclusion relative to open) is a separate
  reproductive-insurance proxy, not AF. PolLimCrop v1 (DOI
  10.6084/m9.figshare.c.6640595.v1) is retrieved via versioned public metadata
  and MD5; paired fruit-set, seed-set and seed-number ratios are crop-only sensitivity, never fill wild
  trait gaps. Source failures, taxonomic matches and complete cases are logged.
* For each source panel, retain distance and categorical dispersal controls
  separately, PGLS lambda grid, same-sample no-self comparison, independent
  E|R and R|E, direct Fabaceae contrasts, non-Fab and bilateral-only panels,
  genus-held-out CV, identical FD source/sensitivity definitions. No pooling
  of different continuous assay units. Report stopped panels and absent overlap.

* Targeted Fabaceae breeding experiments: 17 additional species, of which 13
  are Fabaceae. Pohnpei (10.1093/aobpla/plab038, Table 4) separately derives
  bagged/hand-self and bagged/hand-outcross; retain zero denominators as missing
  and keep tropical island measurements separate as post-establishment sensitivity.
  Kudo et al. (10.1111/j.1365-2435.2005.00961.x, Table 2) contributes six legumes
  with bagged/hand-self seed:ovule and absolute bagged seed:ovule; their near-zero
  absolute success is not coded as meaningful autonomous capability. Source
  counts are not overlap counts; only exact accepted species enter a fit.

* The original four-category dispersal control stopped even at n=79 in v100.1;
  separately fit the occupied categories with at least two observations. This
  explicitly narrows the categorical estimand, discards rare classes, and leaves
  the original four-category panel intact. Distance remains the primary control.
* v100.1 EU main additive distance/phylogeny-adjusted results: E -0.00712
  (95% CI -0.02245, 0.00821), R +0.00675 (-0.01373, 0.02722); conditional
  nominal p=.358 and .513. Fabaceae additive interaction joint p=.804;
  held-genus MSE worsened by 5.72% for specific vs shared additive model.
  The absence of a supported effect before adjusting selfing is not evidence
  of an effect being removed by selfing. Full v100.1 artifact: run 52040192579.

### v100.3: reuse source recovery and wild experiments from completed v90.1

After v100.2 was launched, run 52040646082 (v90.1) was found to have
recovered the required Raz workbook from PMC S3: PMC5095580.1/ncomms13313-s2.xlsx,
exact pre-registered SHA256. That endpoint is now first in recovery order.
The 17 Bennett/Koch values were already collected on v90, and are not
additional independent studies; the Pohnpei/Kudo 17 rows are the targeted
additional evidence relative to that branch (13 Fabaceae). Reuse the v90.1
Bartos/Abdusalam cross-assay records and prior Medicago/Knautia/Centaurium
and Tur 2013 wild studies, not their old FD predictors (different support).
Use same-endpoint expanded cross indices, source-priority wild mixed ratios
with explicit assay controls, and proxy/open-only sensitivity separately.
Known or uncertain apomixis cases excluded from these expanded quantitative
AF/mixed panels. Tur fills only missing Rodger PC species. The exact crop data
archive and alternative published member name are now recognized; require all
1,169 unique row identifiers and needed columns, including a test of quoted
whole-record CSV parsing. No claim of crop recovery until schema passes.

### v100.4: recover pinned taxonomy and distinguish family-specific selfing effects

v100.3 run 52041940832 failed on HTTP 503 retrieving the exact pinned
wcvp_names.rda after successful FD replay; no fitted results from that run.
v100.2 run 52041544936 completed but Raz AF download was unavailable;
the 17 Bennett/Koch rows added only 3 species (0 Fabaceae) to the primary
European bagged-exclusion overlap, and direct-ledger + exclusion was 16
(5 Fabaceae), below the unchanged support gate. The Pohnpei hand-self panel
matched no species there. Thus further arbitrary species searches are inefficient.

- Git checkout the exact WCVP commit first; fallback to raw and official
  Git blob API, independently verify the 2 expected blob hashes. Recover
  strictly hashed AF before other mandatory downloads so its audit survives
  an unrelated input error; no substitution of WCVP releases.
- Quantitative cross-referenced AF joins SFL and FS only as an endpoint-adjusted
  sensitivity with assay intercepts; SFL/FS-specific extended panels remain
  distinct. Binary cross-positive disagreement is excluded, rather than
  treating open-control production as proof of autonomous selfing.
- Primary FD admission remains 3 webs and 2 sources, and all original model
  support gates remain. Separate robustness panels use 2 webs AND 2 sources,
  and 3 webs with >=1 source, not positive results on the original primary set.
- With adequate support, permit different AF slopes in Fabaceae and other
  families. Conditional E|R and R|E tests and Fabaceae-specific E/R comparisons
  use the same complete sample and identical family-by-AF baseline. A
  synthetic coefficient recovery test guards against misattributing family
  differences in selfing response to E/R.
- Export EVIDENCE_QUEUE.csv only as public FD plant names/families lacking
  quantitative AF and possessing distance data in the matched European
  roster, so future literature search targets actual missing species.
  No island occurrence records, trait values, network scores or slopes.

### v100.5: validated PolLimCrop source reuse, no wild imputation

v91 completed run 52042111814 recovered the public crop data artifact
B-v91-crop-recovery-audit, with 1,168 of 1,169 registered line IDs (missing
256). Downloaded and verified normalized CSV SHA256
399db7d20e8f0dae16c7985795ae820bf7e46879162b1ab4b243c90ab7a2ed7e.
The publisher member SHA256 is
7b94f16dc550f194988a8046590eea3130622e89938503559032b6c4c802d6d0.
Permit the exact two known blobs and exact ID set only, preserving the missing
record rather than manufacturing a value. Restore the completed run's artifact
via official Actions download; fallback to public source. Keep crop observations
as separate flower-scale assay sensitivities, never fill missing wild AF
measurements with a cultivar. All v100.4 wild primary and sensitivity tests
remain unchanged.

### v100.6: targeted missing-roster evidence (2026-12-27)

Run 52042963404 (v100.5) recovered the exact AF workbook and audited crop
source but the fixed Europe all-mode roster had 81 taxa (20 Fabaceae);
only 15 (4 Fabaceae) had quantitative cross-referenced AF. Broad mixed
reproductive assurance covered 20 (5 Fabaceae). The 66 missing taxa (16
Fabaceae) in EVIDENCE_QUEUE.csv were prioritized, not a new arbitrary pool.

- Source-ledger `targeted_v1006.csv`: explicitly separate exact cross AF,
  low-replication potted exclusion, directly observed binary evidence,
  crop/historical assays, and audit-only records. Prokop 2024, Convolvulus
  arvensis, establishes zero seed production in 21 unmanipulated exclusions
  with successful hand-outcross reference (n=19). No artificial denominator.
  Braun-Reichert et al. 2021 (also used by v92) provides low-replication
  seed/capsule observations; C. rotundifolia not assigned zero because the
  Colorado Bingham experiment observed positive spontaneous seed production.
- Fabaceae-targeted Valero et al. (Lathyrus latifolius) demonstrates actual
  autonomous pod production but strong within-species variation. Coe and
  Martin (1920) Table III Melilotus albus, and Negri (1984) Lotus
  corniculatus provide quantitative crop/mixed-origin data, never imputed
  into strict wild AF. Darwin Melilotus officinalis is binary only (bound,
  not a point estimate). Medicago sativa is reused not counted as new.
  Unmatched endpoints, self-pollinated-by-hand assays, and inadequate
  evidence remain audit only. The source table includes candidate papers
  with unavailable numerical measurements; no SC-based imputation.
- Preserve v100.5 panels. Add targeted SFL, paired SFL/FS mixture, binary
  observation, wild total-output protocol mixture (including per-plant
  output), a low-replication sensitivity and mixed crop sensitivity.
  The latter is explicitly exploratory; source/endpoint intercepts, retain
  at least two complete taxa per assay, output pre/post-filter counts.
  Crop-only singleton assays cannot yield identifiable adjusted slopes.
- All comparisons retain fixed FD predictors and admission, taxonomic and
  phylogenetic checks, dispersal controls, family-specific AF slopes and
  sample-size gates. Report all/non-Fabaceae/bilateral fits and specific
  Fabaceae E/R terms rather than infer them from the pooled slope alone.
  Complete-case no-self models use the identical support. Evidence queue
  now reflects remaining quantitative cross AF gaps, not broader proxies.

The ledger includes 22 candidate species, 21 exactly in the v100.5 fixed
missing queue (13 Fabaceae); one additional sensitivity-roster species.
This is not 21 new quantitative AF measurements. Darwin's T. procumbens
is recorded under the accepted T. campestre with the synonym documentation;
seed mass, Stellaria media and Reseda lutea observations are binary only.
