# Version-specific mainland donor bibliography recovery — 6 December 2026

[Protected source run 47615526599](https://github.com/zuizui0223/island/actions/runs/47615526599), job 145974675091; [source commit 9d85667](https://github.com/zuizui0223/island/commit/9d85667e6585337c54ec7b8a003a47cea71fd55a). Source-run job steps succeeded, including original ZIP authentication, all five B member hashes, full public GIFT acquisition, synthetic fixture, exact historical-list join and anonymous aggregate upload. Counts below read back from actual job log. Artifact 15972869153, 906-byte ZIP; GitHub-reported SHA256 `4bff60ada5614b8adf61c81f3eb09d93f0f44f01b06a18159502db364af767ab`; ZIP bytes have not been independently downloaded in this session.

Both provider endpoints retrieved all available public metadata at requested version 3.2 before any protected subset join: [lists](https://gift.uni-goettingen.de/api/extended/index3.2.php?query=lists) (3,859 rows, SHA256 `7fc5cd6e1375c99a5ced62093247388d8fa2b5d091c2eec9235a1b6f7c386a33`) and [references](https://gift.uni-goettingen.de/api/extended/index3.2.php?query=references) (951 rows, SHA256 `98da2d6cdc5af8e2ea193bc56b01eec90d9acf707138bca6ba090cb14c4f9894`). No selected IDs were supplied to the provider.

| Historical scope or validation | Result |
|---|---:|
| Original B donor lists | 321 |
| Historical lists found without ambiguity | 321 |
| Exact list, entity, reference and taxon identity | 321 |
| Also matching reference type, subset and region name | 321 |
| Historical distinct reference IDs | 74 |
| Current same-version IDs with one nonempty bibliography | 74 |
| Conflicting bibliography IDs | 0 |
| Reference IDs with all historical lists passing extended match and bibliography | 74 |
| Carrier rows passing extended match and bibliography | 36,689 |

The exact original list metadata and manifest hashes equal those in the [upstream provenance result](HISTORICAL_DONOR_AND_ATOMIC_PROVENANCE_RESULT_20261206.md). All 74 historical reference IDs can now be linked unambiguously to nonempty bibliography text in the retrieved same-version public metadata. This is stronger than matching reference ID alone, but not proof of exact original citation-text bytes (the historical archive lacks full bibliography text) or independent original reference review. It is not permission to redistribute source-derived data. No protected list/reference IDs, selected citations, carrier rows or original taxon identities were exported. Citation inventory construction for actual manuscript use must remain under source custody until reviewed; no new labels, biological fit, source-rights decisions or submission approval.

## 10 December — GIFT mainland donor access-flag and bibliography inventory completed

[Actual source audit](../docs/B_GIFT_REFERENCE_ACCESS_READBACK_20261210.md) and [aggregate](../provenance/B_GIFT_REFERENCE_ACCESS_READBACK_20261210.json): 74 reference IDs, 321 lists and all 36,689 donor carrier rows join current public GIFT 3.2 metadata at the exact normalized keys. Both reference and list flags are 0; no disagreements. The 74 IDs have 72 distinct bibliography texts, including two duplicate-text pairs. A private author-review citation inventory was created, not transferred to Git. No historical flag/text identity or source-specific licence certified; no reviewer access or source release. Island-origin provenance remains separate.
