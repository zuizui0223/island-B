# Article B — independently verified standalone review kit (10 December 2026)

PR [#10](https://github.com/zuizui0223/island-B/pull/10) merged at 99efd5c6cd9155e899c427515dc5897482fb8121. Exact-head [CI run 48454186386](https://github.com/zuizui0223/island-B/actions/runs/48454186386) succeeded, including source-only packaging, a clean extracted-directory verification without Git, and synthetic/import checks. [Author-review kit artifact](https://github.com/zuizui0223/island-B/actions/runs/48454186386/artifacts/16357752715). The manuscript and corrected formatted review package were not changed.

The independently downloaded outer ZIP matched the reported SHA256; its two members, the inner kit ZIP and the CI readback receipt, passed CRC. The inner ZIP matched the build SHA256 and byte length; all 304 manifest files matched their exact lengths and digests and the member roster was exact (manifest plus 304 files). Re-executed the standalone verifier after local extraction, including both Node figure renderers; all five SVGs reproduced byte-for-byte. No protected source archive was opened.

| Verification | Result |
|---|---|
| Numerical SI tables exported as text-preserving CSVs | 24 tables, 196 rows |
| Archived-report/figure-input/head-aggregate source table checks | 23 tables |
| S21 | Exact earlier manuscript table only; not independently recomputed from the held full panel sources |
| Original migrated code hashes | 128 files |
| Active manuscript relative links | 92 |
| Figures | 5 byte-identical replays |
| Standalone CI synthetic/import checks | 12 core checks, 13 unit tests, 3 additional fixtures, 5 entrypoint smoke checks |

The kit includes the five original input hashes and named arguments for ten local analytic tasks and three prediction tasks, plus the head sensitivity input description. It does not include raw or protected biological records, private queues, credentials, or the 120 internal + 30 external prediction-panel tables. It is not a complete empirical reproduction, independent biological replication, source permission, public deposit, or established reviewer-access mechanism. S21 and the unavailable full prediction panels remain a material verification limitation.

See [exact receipt](../provenance/B_REVIEW_KIT_READBACK_20261210.json) and [access decision and unsent editorial inquiry](ER_REVIEW_ACCESS_DECISION_20261210.md). Proceed only with author approval, source-specific rights and a lawful, editor-accepted access route. No external communication, new DOI, source transfer, data release or submission was performed. The corrected 10 December Word/PDF package remains the active author-review manuscript.
