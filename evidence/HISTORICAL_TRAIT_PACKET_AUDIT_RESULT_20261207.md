# Historical floral-evidence packet recovery — 7 December 2026

## Purpose and fixed inputs

The original promoted trait-evidence artifact from run [32702160934](https://github.com/zuizui0223/island/actions/runs/32702160934) and the reviewed-public-web provenance artifact from run 32710232989 are no longer listed. A bounded exact-name Drive search for those archives, `reviewed_source_lineages` and the original integrated-coverage input returned no matching files. This does not establish absence of a separately preserved owner-local copy.

This audit instead checks committed historical evidence packets in the exact source-run checkout `82ea5608a70d9b76ff9619f66dc5cbaaa4f2573b`. It is not another comparison against the later v1 trait ledger. The two fixed roots are `data/v2/staging/traits/direct_llm_pilot/` and `data/v2/staging/traits/open_web_pilot/`; evidence/curated/reviewed records and audit files are selected by the versioned filename rules, with unreviewed, candidate, conflict, holdout and inventory filenames excluded. Every selected blob is authenticated against the historical Git tree. The original B archive and all five frozen members are authenticated; the 2,234-species, 6,702-cell reference and 928-island cohort are unchanged.

An exact candidate requires the original accepted species, trait, single state, species_direct scope, high/medium quality, a nonempty original lineage, cited URL and excerpt, and no inference rule. The stronger archived review match requires exact state and quality, deterministic candidate ID and content-hash metadata, matching excerpt and lineage fingerprint, and an accepted individual audit with positive identity/value/provenance flags, no cultivar contamination and no conflicting audit token. These are evidence leads, not independent rereading of each original source, selected-observation identity, or release permission.

## Completed source audit

[Successful run 47757114586](https://github.com/zuizui0223/island/actions/runs/47757114586), job 146422888430, [source commit 95bced5](https://github.com/zuizui0223/island/commit/95bced52eac3041a12e75c433ee1eafbda371279). All 263 selected historical blobs authenticated (125 evidence candidates, 138 audit candidates). Of these, 81 evidence and 81 audit files meet the fixed schema. Read 71,391 evidence rows and 71,581 audit rows; repeated packets are not independent observations. The file manifest digest is `19954a277a4b311106e7a65fd52de839e29b9ae3b62af263a06b84c9ab4d4865`.

| Match stage | Floral colour | Floral form | Floral symmetry | Cells | Species with all three |
|---|---:|---:|---:|---:|---:|
| Exact species/trait key present | 28 | 27 | 38 | 93 | 9 |
| Direct original-source locator present | 26 | 26 | 38 | 90 | 9 |
| Exact original single state | 26 | 26 | 38 | 90 | 9 |
| Exact original state and quality | 26 | 26 | 38 | 90 | 9 |
| Candidate integrity metadata | 26 | 26 | 38 | 90 | 9 |
| Matching individual archived review | 26 | 26 | 38 | 90 | 9 |

All 90 matched cells have one matching lineage in this screened packet universe; none has another qualifying different single-state lead here. This is not evidence of global uniqueness or absence of conflict outside the screened files. The 90 cells are 1.34% of the frozen B reference; 6,612 do not have a qualifying archived reviewed match under this specific schema/path rule. Do not infer that these cells lack any source. Nine species have all three values matched. A total of 3,322 unique accepted audit tokens occur in the source packets, not 3,322 B values.

The first run [47756969732](https://github.com/zuizui0223/island/actions/runs/47756969732) passed source authentication and synthetic fixtures but stopped during final coverage accounting because a local file path shadowed the reference pivot. The correction stores the reference species before iterating paths; all admission rules and original data are unchanged. The corrected run succeeded. [Anonymous aggregate](HISTORICAL_TRAIT_PACKET_AUDIT_AGGREGATE_20261207.json), artifact 16033045149, 1,169 bytes, reported ZIP SHA256 `3c2aecb970d2a677158148ecacdd048f80686664002550de02ce5a0805734e44`. Parsed successful stdout; ZIP bytes not independently downloaded.

## Source and rights decision

The result recovers original-era, individually reviewed source leads for 90 exact B values. It does **not** prove that the missing promoted ledger selected those exact source records; source membership in earlier integrated inputs and historical resolution/exclusion decisions still require reconstruction. The later v1 candidate overlap (6,463 exact values / 6,003 state-and-quality matches) is a separate evidence universe. Do not sum the two counts or transfer the later axis-level release decision to atomic B traits. Historical original-observation identities newly certified: zero. Actual B-cell redistribution permissions newly certified: zero.

The 44 evidence and 57 audit candidate files not meeting the common schema are explicit unassessed formats, not negative evidence. A bounded schema-mapping audit of the 44 evidence files is a distinct next source-recovery step, conditional on their actual historical field definitions. Source-specific permissions and actual underlying evidence must be verified before release; no automatic adoption or publication of selected sources. No new biological fit or origin/trait assignment. Both review PRs remain draft/unmerged.
