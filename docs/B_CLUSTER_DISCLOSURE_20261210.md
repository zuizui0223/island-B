# Article B — structural disclosure audit and output-only review gate (10 December 2026)

## Actual execution and decision

The earlier [minimal review capsule](B_MINIMAL_REVIEW_REPLAY_20261210.md) reproduces the published broad genus-count, radius-one, n15 endpoint. Removing literal identifiers is insufficient for release. This follow-up tests structural identifiability under known group membership, then verifies an output-only allowlist. No island-level outcome is reconstructed or emitted; no new ecological estimate, fit or trait label. The original manuscript, SI, five figures and all submission/rights gates remain unchanged.

The preserved archive and all five original member hashes, capsule SHA256 715b72cd12be99ab01f1160a89083edc09904607994e4aac484533994a0137bc, and original 927 matched roster slots were authenticated locally. The incidence input is still read using only island_id and accepted_species. Reconstruct eligibility and both cluster memberships, not the biological scores. The 53 high-latitude slots have no capsule vectors; the measured disclosure scope is the other 874 islands.

## Conditional structural identifiability

Consider the two cluster partitions (spatial block and first mainland source). A singleton group gives one island's score directly if that group's membership is known. More generally the linear constraints from both partitions identify some individual coordinates even where neither group is a singleton. Use the corresponding bipartite incidence graph, accounting for parallel edges, and independently check the result by numerical row-space analysis of its signed incidence matrix. No observed score vector is solved for in this procedure. Four synthetic cycle/bridge/parallel/singleton fixtures passed, and graph and SVD results agree in all three reportable regions.

| Region | Islands | At least one singleton group | Both singleton groups | Conditionally identifiable individual coordinates | Additional beyond singleton | Constraint rank |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Tropical | 106 | 26 | 7 | 36 | 10 | 56 |
| Northern midlatitude | 742 | 25 | 5 | 29 | 4 | 93 |
| Southern extratropical | 26 | 11 | 4 | 12 | 1 | 17 |
| Total | 874 | 62 | 16 | 77 | 15 | 166 |

Thus 77/874 (8.81%) of the reportable island coordinates are uniquely determined by exact group means **conditional on knowledge of the exact group memberships and correspondence to the capsule ordering**, including 15 not directly exposed by a singleton. The remaining 708 dimensions of the linear system are underdetermined; this does not establish that the other 797 individual values are safe, because additional side information, feasible-value constraints, cross-metric relations and other releases can change identifiability. It is not an observed attack success rate or a claim that confidential biological observations are personally identifying. An individual score is a derived island-level value, not a raw species/trait record. No per-island values or group IDs are exported.

The executed [structural audit](../analysis/source_audit/audit_b_cluster_disclosure.py) SHA256 8c67e6a5c635cda0d169a658da9b9e641a3e2498f5c16d2f282233123ee8e4bc and [aggregate counts](../provenance/B_CLUSTER_DISCLOSURE_20261210.json) SHA256 81b26853d1ead9648454ff5d228c9ce24bcacfbdbca5025f2bfe792b1f2f3244 retain only regional counts and checks. The capsule is not approved for public or reviewer distribution.

## Tested output-only boundary

The actual [output gate](../analysis/source_audit/b_review_output_gate.py) authenticates the prior capsule, original aggregate ZIP, exact previously executed minimal replay verifier and the committed regional-summary receipt. It re-executes the existing numerical verification on the private capsule (no raw archive or biological fit), then constructs a new output object containing only the previously reported 12 regional raw/adjusted estimate-and-interval sets, support counts and explicit limitation/permission flags. It requires exact object equality to the allowlisted summary, rather than simply deleting known identifiers. All 36 internal numerical sets passed and the 12 output sets match the existing committed summary exactly. The actual owner-local output is 2,446 bytes, SHA256 46ba6a0b1e2fa807293af0a7ecc86d069ead0ba166b70793fafb37aaa83d3890. Six negative tests reject extra vectors, an additional identifier field, changed numeric value, appended value, false approval flag and a fabricated unsupported estimate. The [execution receipt](../provenance/B_REVIEW_OUTPUT_GATE_20261210.json) records those tests; executed code SHA256 8c0c97ee469ad2c5131d3b12941eab2781c06ff0f7bbce0c71d4e05d3c831b02, receipt SHA256 cadee9cf76dd871d3067f00e66d56e844bb330eabbf36c3dff8cfbae0882aad7.

This is a scoped output gate, not a sandbox, differential privacy, access-control deployment, complete security audit or reviewer invitation. An approved custodian would execute the code without granting unrestricted shell access or access to source files/diagnostic logs, and disclose only explicitly approved output. The output repeats prior regional summaries, so it is not an independently executable reanalysis for reviewers who cannot see the capsule. It does not replace lawful reviewer access to underlying inputs if required by the editor. No automatic release of any output, original inputs or code rights is authorized.

## Replay within authorized custody

```sh
python analysis/source_audit/audit_b_cluster_disclosure.py \
 --authorized-local-inputs --archive /private/original.zip \
 --capsule /private/cluster_capsule.json --output /private/disclosure.json
python analysis/source_audit/b_review_output_gate.py \
 --capsule /private/cluster_capsule.json \
 --baseline /private/b-rarity-geometry-original-aggregate.zip \
 --verifier analysis/source_audit/b_minimal_review.py \
 --prior provenance/B_MINIMAL_REVIEW_REPLAY_20261210.json \
 --output /private/output_view.json
```

Executed locally with Python 3.13.5, NumPy 2.3.5, pandas 2.2.3, NetworkX 3.6.1 (structural audit). Run outside hosted CI and protected inputs outside Git. Never expose the capsule merely to allow a third party to recompute a bootstrap interval. Further identical replay/disclosure audits are not needed absent a new access arrangement or material dataset. Next gate is author-approved EOI/office contact and source-specific authorization, not additional biological or privacy computations. No EOI, email, reviewer account, deposit, licence selection or submission.
