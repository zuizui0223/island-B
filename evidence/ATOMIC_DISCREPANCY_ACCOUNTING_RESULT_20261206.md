# Historical B atomic discrepancy accounting — 6 December 2026

[Source run 47615770327](https://github.com/zuizui0223/island/actions/runs/47615770327), job 145975433252, SUCCESS; [source commit 1a919f8](https://github.com/zuizui0223/island/commit/1a919f8377b747f7e83ee8824f532e358ed9b1d8). Original and later v1 source ZIP hashes, all five frozen input member hashes, and the v1 atomic ledger hash were verified in the protected source runner. Synthetic discrepancy/quality fixture and actual data accounting passed. Anonymous artifact 15973362059 (964-byte ZIP), GitHub-reported SHA256 `79912252de395190b7b41782a5e8be17172b6ffae6ec3caf4ecf0fa25f9684fa`; figures below read back from the successful job log, not from independently downloaded ZIP bytes.

| Axis | Exact single state | Different single state | Later multiple states include old state | Missing species-trait key | Total |
|---|---:|---:|---:|---:|---:|
| Flower primary color | 2,184 | 4 | 38 | 8 | 2,234 |
| Floral form | 2,093 | 132 | 0 | 9 | 2,234 |
| Floral symmetry | 2,186 | 5 | 0 | 43 | 2,234 |
| Total | 6,463 | 141 | 38 | 60 | 6,702 |

The 239 non-exact values are not explained by the state-set serialization versus literal normalized-value representation: both exact-match definitions produce the identical 6,463 rows, all resolved and carrying candidate lineage tokens. The historical PR138 normalizer uses `selected_quality` before `quality`; the later v1 ledger contains both fields, and their values agree for all 6,463 exact-state matches. Thus the 460 quality mismatches relative to B are not a field-selection artifact. Exact state and quality jointly match for 6,003 values. Floral form accounts for 132/141 different single states and 397/460 exact-state quality mismatches. No reason for a changed biological value has been inferred.

An inventory scan in the exact original progressive source archive found one file whose basename is `direct_species_trait_ledger.csv.gz` or `resolved_direct_species_trait.csv.gz`. This is only a precursor candidate count, not yet evidence of the original source ledger identity. The next specific test is to apply the historical PR138 direct normalization and compare the complete compact direct ledger and selected B rows, while withholding any claim of original provenance until equality and ancestry are checked.

No protected identities, trait values, or source tokens exported. No changed labels, new effect fits, reuse-rights decisions, or submission approval.


## Archived precursor identity check completed

[Run 47615948736](https://github.com/zuizui0223/island/actions/runs/47615948736), job 145975978285, SUCCESS; [commit 4b06026](https://github.com/zuizui0223/island/commit/4b0602659c418fa1741a0f13be6d9157aaf18304). Anonymous artifact 15973301522 (1,181 bytes), GitHub-reported SHA256 `b4b110812e323d3e32a9f809b90276881935b8757b72cc772463b4f9bbca1fbc`. Counts read back from job logs, no independent ZIP download.

The sole candidate is under the progressive trait-source directory and its SHA256 equals the later v1 direct atomic ledger exactly. Its normalized resolved table contains 134,268 rows, compared with 132,288 original compact direct rows. There are 131,501 shared species/trait keys and 126,143 exact state-and-quality matches. The full historical table cannot be reconstructed from this candidate. On the B subset all 6,702 discrepancy results repeat exactly. Therefore the file is not a recovered distinct historical precursor; neither original observation lineage nor rights are established. The older source run 32702160934 currently lists no artifacts via the connector, so recovery requires a separately preserved historical source or new source-level review. Stop further comparisons of the same v1 bytes; maintain the frozen B labels.
