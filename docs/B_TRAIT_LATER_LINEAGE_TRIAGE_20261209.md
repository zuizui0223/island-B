# Frozen Article B — source-pointer triage of unresolved historical candidate cells (9 December 2026)

## Scope and authenticated inputs

The [completed original-era overlap](B_TRAIT_TIER_OVERLAP_CUSTODY_20261209.md) remains unchanged: 2,871 of 6,702 frozen cells have qualifying original-era locator candidates, and all 1,257 package/workflow membership candidates are inside this set. The 3,831-cell complement is the target of this follow-up. The frozen reference remains 2,234 species × three traits. This is not a new biological analysis or a new trait table.

The owner-only restored original archive SHA256 remains b7d7f357d9d4d93062abc4671f27434725f6e0da07c48c1c574c2b601c64f999. All five frozen inputs and the earlier aggregate receipt were authenticated; the original-era locator and individual-review sets were reproduced using the pinned original producer scripts. No repeat of the historical package-gate replay or historical API queries. Four additional original-archive members were authenticated: the later atomic direct ledger, direct-only snapshot ledger, its manifest, and the archived reviewed-source records. The snapshot and atomic table are different representations of the same source-scale campaign (snapshot run 34191508045), not independent datasets or necessarily independent observations.

[Executed code](../analysis/source_audit/audit_b_later_lineage_triage_20261209.py), SHA256 bb518e76aa201d67ebca98d6ec0aed109c5a5611a48cc062dfdcf0ca62595c6b; [exact aggregate](../evidence/HISTORICAL_TRAIT_LATER_LINEAGE_TRIAGE_AGGREGATE_20261209.json), SHA256 9c7c0e841f8123cafbe71b4f10201ae88a6cb5e4860bbd63ec0b74d579306e78 (10,022 bytes). Local synthetic fixtures and actual private-input replay completed. No public transfer of the underlying records.

## Results

| Candidate class | All 6,702 cells | Complement of original 2,871 |
| --- | ---: | ---: |
| Later atomic exact-state pointer | 6,463 | 3,607 |
| Later atomic exact-state-and-quality pointer | 6,003 | 3,536 |
| Snapshot exact-state pointer | 5,909 | 3,057 |
| Snapshot exact-state-and-quality pointer | 4,602 | 2,965 |
| Either later representation: exact-state pointer | 6,469 | 3,612 |
| Either: exact state and quality | 6,025 | 3,557 |
| Both: exact state and quality and shared literal lineage token | 4,580 | 2,944 |
| Both: exact state and quality but disjoint tokens | 0 | 0 |

The original-era and later-state-pointer union is 6,483/6,702 (96.73%); 2,044 species have candidate pointers for all three traits under this broader definition. The union using later exact state **and** quality is 6,428/6,702 (95.91%), with 2,019 triple-covered species. The snapshot contributes only five additional state-pointer cells and 21 additional state-and-quality-pointer cells within the original complement beyond the atomic ledger. Do not double-count or infer replication. The separate 326 archived later review records include 69 floral records, but none has a focal species-trait key. Consequently they contribute zero newly reviewed focal cells.

| Mutually exclusive review priority in 3,831-cell complement | Colour | Form | Symmetry | Total |
| --- | ---: | ---: | ---: | ---: |
| Both later representations match state and quality, shared lineage token | 1,382 | 764 | 798 | 2,944 |
| Other exact-state-and-quality pointer | 13 | 480 | 120 | 613 |
| Exact-state pointer, quality discordant in both available matching representations | 34 | 19 | 2 | 55 |
| No exact-state pointer or matched later cited review record | 43 | 132 | 44 | 219 |
| Total | 1,472 | 1,395 | 964 | 3,831 |

The archived later reviewed-record priority class is empty. Of the 3,612 newly traceable cells, 2,038 have at least one syntactically valid URL or DOI token (840 colour, 973 form, 225 symmetry). These are retrieval leads, not page-access or quotation verification. Other families include Pladias (1,609 cells), BIOLFLOR (559), dataset tokens (325), origin tokens (172), eFloras treatment tokens (136) and Baseflor (100); family counts overlap. A total of 217 cells in the original complement have an older matching-state candidate before the original quality/exclusion checks; keep those checks intact.

## Owner-local execution and remaining work

An owner-local JSONL review queue with 3,831 unique species-trait keys was written with mode 0600 and verified. It retains the frozen states, later candidate tokens, and priority assignment; it is deliberately **not** in Git, this aggregate or an Actions artifact. It is reproducible using the restored original archive, pinned historical checkout and original custody scripts (see [owner-local restoration instructions](https://github.com/zuizui0223/island/blob/8371866119e5012cade52ed9e77df4013e5ab371/docs/B_TRAIT_TIER_OVERLAP_OWNER_LOCAL_20261209.md)). Set PYTHONPATH to the existing authenticated custody scripts and run:

```sh
python analysis/source_audit/audit_b_later_lineage_triage_20261209.py \
  --archive /private/original.zip \
  --historical /private/historical-checkout \
  --prior-receipt evidence/HISTORICAL_TRAIT_TIER_OVERLAP_AGGREGATE_20261209.json \
  --output /private/later_lineage_triage_aggregate.json \
  --owner-local-queue /private/owner_only_later_lineage_review_queue.jsonl
```

Prioritize source verification of the explicit URL/DOI leads and resolving structured provider IDs; new untargeted searches can be limited to the 219 cells without later exact-state pointers. Original historical selected-observation identity, actual source statements, historical versus current licenses, and source-specific redistribution permissions remain separate requirements. Even the original-era 2,871 cells are candidates, not certified original selections. No new original selected-lineage cells or rights certified; no new trait labels, biological fits, human approval, data release or submission. Do not substitute a later ledger for the original frozen values, or treat matching representations as independent support.

## Subsequent feature-specific correction

The [Pladias feature audit](B_PLADIAS_FEATURE_SCOPE_20261209.md) shows that later snapshot source tokens can be inherited from other traits: 926 mixed-feature and 21 unrelated-feature-only cells in its 1,609-cell family scope. The atomic ledger has 1,588 matching state/quality and trait-specific features, zero unrelated Pladias features. All 21 other-feature-only cells have alternative-family pointers, not certified sources. The 6,483-cell broad union above remains a retrieval diagnostic only; it is not a count of trait-specific or verified source citations. Prioritize atomic, feature-specific evidence and actual statements. No frozen label changed.

## BIOLFLOR/FloraWeb feature check

The [BIOLFLOR audit](B_BIOLFLOR_FEATURE_SCOPE_20261209.md) independently confirms the snapshot inheritance problem: of 559 family-pointer cells, only 80 are atomic form candidates, while 479 symmetry cells have a form token inherited in the snapshot. Source-specific verification should start with atomic pointers, not the merged snapshot. The earlier aggregate gives a historical-plus-atomic-only state-pointer union of 6,478 and state-and-quality union of 6,407; these remain retrieval leads, not source evidence or rights. No raw historical source file or current species-page values were obtained in this follow-up.
