# Article B — origin-blind central-endpoint replay and minimal controlled-review capsule (10 December 2026)

## Purpose and scope

Following the author-approval checkpoint, distinguish the computation of the broad recorded-flora result from the missing historical island-native provenance. This is an actual owner-local replay of one existing estimand, not a new biological hypothesis test, label correction, native analysis, independent replication or submission. The original 10 December manuscript and corrected review package remain unchanged.

The [previous head-coding sensitivity](B_HEAD_ISLAND_SENSITIVITY_20261209.md) already established numerical equivalence within a documented post-diagnosis adjusted tolerance. Here the new operation is to **remove island-origin status from the data read by the broad endpoint**, and to test whether its published point estimates and resampling intervals can subsequently be reconstructed from a smaller derived object that contains no actual species, island, spatial-block or mainland-source identifiers. This addresses technical minimization, not legal clearance.

## Actual empirical replay

The restored owner-only archive SHA256 and CRC and all five original member digests passed. Read only 16 required columns across the five original inputs: five trait columns, two island incidence columns, three geography columns, four donor-assignment columns and two mainland species-list columns. The island status-flora input is parsed using **island_id and accepted_species only**; the original file digest still authenticates the complete compressed member. No origin_status, endemic_status or status_source column enters the calculation. The frozen 2,234 species, 100 occupied reference profiles, genus-count rarity bins (37 rare, 11 common), 928 eligible islands and 81,635 focal pairs reproduce.

For the all-recorded, 15-distinct-genus, genus-count rarity, radius-one endpoint, retain the original five donor assignments, exact-name exclusion from donor pool, sampling unit, rarity thresholds, exact dynamic-programming coverage, uniform-profile geometric correction, two 1,000-draw seeds and 1,999 bootstrap resamples. The original geometry aggregate ZIP SHA256 4f3d7f8bd0555b631bb854c0865193fd4891227929d78eafa46224aabfd4ea2f and inner JSON SHA256 9cc4ef3bb751f4f8b6c918e8840602fa13f80aa019dd280e443174196aed163e are verified. The synthetic dynamic-programming comparison against exhaustive enumeration passes.

All 927 original n15 matched slots are present, including the 53 unsupported northern-high-latitude islands. This denominator is specific to the archived n15 geometry diagnostic, not the separate general mainland-comparability denominator in the manuscript.

| Region | Islands / blocks / first sources | Adjusted gap, block-equal (pp) [95% interval] | Adjusted gap, source-equal (pp) [95% interval] |
| --- | --- | --- | --- |
| Tropical | 106 / 42 / 36 | -3.593868 [-4.985578, -2.243246] | -3.555440 [-5.069268, -1.981329] |
| Northern midlatitude | 742 / 52 / 65 | -3.666391 [-5.217523, -2.184132] | -2.930870 [-4.295993, -1.623391] |
| Southern extratropical | 26 / 13 / 11 | -1.140732 [-3.520981, 1.068589] | -2.241173 [-4.491508, 0.022375] |
| Northern high latitude | 53 / 7 / 3 | Not estimable | Not estimable |

All 18 raw point/interval sets (three metrics × two cluster weights × three supported regions) match the original aggregate exactly. All 18 adjusted sets (adjusted score and its two seed-specific variants) agree within the **previously established post-diagnosis** tolerance of 1e-6 in proportion units. Maximum adjusted difference across point and interval values = 6.51279483440681e-7 proportion units, or 0.00006512795 pp. This is not a bit-identical adjusted replay; the current Python 3.13.5 / NumPy 2.3.5 / pandas 2.2.3 environment differs from the historical environment, and the exact source of the small numerical discrepancy remains unisolated. No primary estimate or scientific gate is replaced.

## Standalone second-stage verification

The actual private review capsule is 48,491 bytes, SHA256 715b72cd12be99ab01f1160a89083edc09904607994e4aac484533994a0137bc. It contains 36 ordered cluster-mean vectors, totaling 1,314 numeric values, for the six island-minus-donor metrics, both weights and three reportable regions. The northern-high-latitude slot retains only its support counts and no estimates. The capsule preserves the original sorted group order for exact seed-compatible resampling, but contains no actual group keys or raw biological rows. It is **not demonstrated anonymous against linkage attacks**; ordered cluster means, singleton groups and cross-metric relationships could be identifying or disclosive. No release authorization is inferred. It remains owner-local, not in Git or hosted CI.

In a separate local directory containing only the code, capsule and authenticated prior aggregate ZIP (no raw archive or original input files), recomputed all 36 estimate/interval sets from the cluster vectors. The outputs are identical to the first-stage receipt except for the execution-mode flag. Within-vector algebra checks include rare minus common and the mean of the two adjusted seed scores. Deliberate alteration of an adjusted cluster mean was rejected with both the original expected SHA256 and a recomputed digest (the latter fails arithmetic reconciliation). These are targeted checks, not a security guarantee against every tampering pattern. Full biological roster construction, genus assignment, individual score generation and cluster membership cannot be verified from the vectors alone.

Actual executed code: [b_minimal_review.py](../analysis/source_audit/b_minimal_review.py), SHA256 38f4941c57315a93be77e164654f687852103c04e1eb48af32d50a4b820ac3e0. Exact local first-stage receipt SHA256 e73f525268963b0e58283813dee5d9dfff778adbd1d763fa474bdb34e1231a60; standalone receipt SHA256 c2f3a81f17d471d3f6f2d4b6c895044bcf0cc052ed62c012f3b021a6ffe7d6f3. [Committed non-identifying aggregate receipt](../provenance/B_MINIMAL_REVIEW_REPLAY_20261210.json), SHA256 95ad98536c9c87421f4139495208f9a79481c7c28899c7eee494c43bd01f6834, retains the raw and adjusted regional summaries at six decimal pp precision, support, all comparison/tamper results, and explicit permission flags. No vectors are committed.

## Claim-specific interpretation and access boundary

| Manuscript claim | Effect of missing original island-origin provenance | Verification / minimum proposed access |
| --- | --- | --- |
| Broad rare-neighborhood deficit at equal genus richness (Fig. 1, corresponding all-recorded S2–S3 endpoint) | The selected endpoint does not use island-origin labels. It remains conditional on the frozen GBIF incidence, trait coding and mainland donor roster. | The new private vectors reproduce estimates and uncertainty; full input replay still requires authorized exact incidence, traits, geography and donor membership. Other S2–S3 scopes/endpoints not reestimated here. |
| Prospective same-five-genus comparison (Fig. 2) | Keep failed prespecified comparison; distinguish all-recorded and documented-native scopes. | Existing verified aggregate and authorized same-k inputs. Not replayed in this task. |
| Documented-native frame and exact disputed-membership envelope (Figs. 3–4; S8–S20) | Directly depend on recorded island-origin categories and incomplete historical source attribution. The 15/8/9 native-support failure is unchanged. | Exact frozen labels, explicit source/conflict limitations and authorized sensitivity inputs; the missing original GIFT source rows cannot be reconstructed by this capsule. |
| Matched-marginal conditional prediction (Fig. 5; S21–S22) | Separate empirical cohort; native subpanels require origin interpretation. | Verified 150 fitted/unsupported panel aggregate slots under source custody. Actual biological model refit and external nested semantics remain separate. |
| Head-coding sensitivity (S23–S24) and other diagnostics | Specific counterfactual and auxiliary analyses retain their own scope. | Existing verified numerical summaries; no further refit or change in accepted traits here. |

The key operational change is that a reviewer could potentially check the principal broad endpoint's uncertainty without receiving the species-by-island table, **if** the authors, providers, custodian and editor approve a scope-appropriate controlled arrangement. This does not satisfy every review requirement or remove the need to disclose missing original source identities. Mainland GIFT native membership still enters the comparison pool; GBIF attribution, floral-source rights, code licensing, original input access and author/EOI decisions remain open.

## Local execution only

Use the original source archive and the archived rarity geometry aggregate in an authorized local environment:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python analysis/source_audit/b_minimal_review.py \
  --authorized-local-inputs --archive /private/original.zip \
  --baseline /private/b-rarity-geometry-original-aggregate.zip \
  --capsule /private/cluster_capsule.json --output /private/stage_receipt.json
```

With a separately authorized exact capsule, no raw archive is needed for the numerical second-stage check:

```sh
python analysis/source_audit/b_minimal_review.py \
  --baseline /authorized/b-rarity-geometry-original-aggregate.zip \
  --capsule /authorized/cluster_capsule.json \
  --expected-capsule-sha256 715b72cd12be99ab01f1160a89083edc09904607994e4aac484533994a0137bc \
  --output /private/standalone_receipt.json
```

Do not upload the private capsule to Git, hosted CI or an external archive merely because identifiers were omitted. No source permissions, reviewer access, external communication, EOI submission, final author approval, new labels, new hypothesis test or manuscript revision.

## 10 December — structural disclosure and output-only gate completed

[Actual disclosure audit and output gate](B_CLUSTER_DISCLOSURE_20261210.md): with the two exact cluster memberships known, 77/874 reportable island coordinates are identifiable from the private cluster means (62 singleton-exposed, 15 additional). No actual individual values reconstructed. Graph/SVD agree and four synthetic fixtures pass. Do not distribute the vector capsule. The owner-local output gate verifies 36 numerical sets and emits only the already reported 12 regional estimate/interval sets, with exact summary equality and six negative tests rejected. This is not a deployed reviewer sandbox or rights clearance. Maintain source/author/editor approvals and disclose limitations; no further identical numerical audit required.
