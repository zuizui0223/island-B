# v52 Step 1: northern random-depth falsification

Protocol frozen before outcomes at d78bf2749a8c2f6ff376a3cd5f82f375ad2e19f9. No changes to manuscript, reference, original 848-island cohort, v46-v51 analyses, or independent flora gate. This is Step 1 only. Owner-local protected archive verified by SHA256; no row-level inputs or outputs exported.

All 106 tropical targets had all 64 valid draws in each arm (6,784 draws each). Count matching used 716 distinct northern islands, 47 blocks, 60 first donors; relative coverage matching 736, 51, 64. Tropical 42 blocks, 36 first donors. Both validity gates pass. Repeated draws are not independent islands.

## Primary endpoint: rare-minus-common excess over genus identity null (pp)

| Scenario | Tropical actual | North thinned | Tropical minus north |
|---|---:|---:|---:|
| Exact shared and candidate counts | 4.478 | 2.746 [0.862,4.291] | 1.731 [-0.744,4.311] |
| Relative recorded donor/shared coverage | 4.478 | 3.597 [1.651,5.466] | 0.881 [-2.043,3.754] |

Unthinned North benchmark from v47 +0.928 [-0.955,2.811] pp. Species-null diagnostic contrast: counts +2.512 [0.100,5.012], relative coverage -0.080 [-3.223,3.157]. Tropical +4.420 vs coverage-thinned North +4.500 pp for the species-null residual.

Achieved exact count balance: mean candidate count 143.509, shared count 31.104 on both sides. Relative coverage targets: mean donor direct-trait fraction 1.8479% tropical vs 1.8486% thinned North; effective shared/full-roster fraction 2.4618% vs 2.4631%. In that arm absolute counts differ (North 55.19 candidate and 12.33 shared vs tropical 143.51 and 31.10). This is expected because raw mainland and island roster denominators differ. Neither arm matches absolute size and coverage simultaneously. Both preserve observed shared and donor-only memberships within sampling strata. Denominators are observed rosters, not complete native floras. No true completeness or MNAR correction.

## Frozen decision: INCONCLUSIVE

Neither primary contrast meets both >=2 pp and lower bound >0; intervals are too wide to demonstrate practical equivalence within +/-2 pp. Hence neither 'robust to random depth' nor 'artifact-compatible' frozen criteria pass. Positive North excess under random degradation in both arms shows that the observed endpoint can increase from depth reduction alone; relative coverage can produce an excess of comparable magnitude. This weakens the case for a distinct tropical biological mechanism, without proving the tropical effect is wholly artifactual. The native flora independence/completeness gate also remains unresolved. Do not promote tropical biological interpretation, proceed to Step 2/3, or modify manuscript. The conservative v46 chance-loss emphasis is defensible if a framing decision must be made now. New independent coverage evidence would be needed to promote tropical story.

Intervals: 2,000 approximate independent-region cluster multiplier draws for each of spatial block and first-donor clusters, weighting northern data within target and then taking equal-target estimate with target cluster weights; envelope of intervals. Conditional on observed geographic sampling, realized thinning repetitions, and fixed reference; not a formal power/equivalence proof nor independent flora validation. The genus-identity null uses 128 permutations per thinned draw with exact within-genus analytic probabilities, whereas tropical actual recovers v47 two 512-draw seeds. Species-null is analytic. No target outcome used in northern matching. 

## Replay
```sh
python analysis/b_tropical_gate_v52/run.py --private-pickle PRIVATE_V49_PICKLE --archive PRIVATE_ARCHIVE --output EXISTING_PRIVATE_OUTPUT_DIR
```

CI verifies synthetic thinning and exact-sampler fixtures and aggregate checksums, arithmetic, count balance, validity and pre-frozen gate. Actual 13,568 biological draws were computed owner-local, not GitHub runner; GitHub only verifies published aggregate and code. No raw biological data in the repository.
