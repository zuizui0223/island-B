# Targeted current GBIF registry citation-gap audit — 8 December 2026

The [completed campaign census](GBIF_CAMPAIGN_DATASET_METADATA_AUDIT_20261208.md) identified all 2,963 acquisition dataset keys and DOIs. No observed citation exists for 1,004 keys, and three have multiple observed variants. The 1,956 previously resolved keys will not be requested again. This follow-up authenticates the existing readback ZIP and its exact 2,963-row inventory, selects precisely 1,007 unresolved/variant keys, and requests only public registry metadata (GET /v1/dataset/{key}; [official API](https://techdocs.gbif.org/en/openapi/v1/registry-principal-methods)).

Current registry citation, DOI, title, license and status are date-stamped in a separate allowlisted CSV. UUID and DOI must both agree to count a current citation as a candidate for a missing historical citation. DOI disagreement, missing citation, deleted or duplicate metadata, and HTTP failures are retained. Original download citation fields are never overwritten. Current licensing metadata does not certify the historical record-level license and does not itself clear redistribution rights. These counts are not the B-retained occurrence subset.

Seven synthetic tests precede the bounded public census. The original acquisition request, scientific results, manuscript, protected sources, permissions and submission are untouched. Do not rerun the original 103-download census. Review the actual receipt and candidate coverage before making any editorial claim.

## Successful public registry census

[Run 48062818995](https://github.com/zuizui0223/island-B/actions/runs/48062818995), exact head `711036e88b959d779776ca428a7f0d6f3844e9ac`, job 147465018676, passed seven synthetic tests and returned all 1,007 target keys. 1,006 UUID/DOI identities agree; one differs. 1,003 of the 1,004 missing-citation keys have a current citation with exact identity, covering 5,126 of the 5,129 historical missing rows as candidates, not replacements. Current licenses among the 1,006 exact matches: 718 CC BY 4.0, 122 CC0, 166 CC BY-NC 4.0. Two deleted and two duplicate-designated entries were reported (may overlap). [Artifact 16169902065](https://github.com/zuizui0223/island-B/actions/runs/48062818995/artifacts/16169902065), 135,429 bytes, SHA256 `ac5ff9d989e4662aded798d8ce72d081e70646967b2276b2759123121bfc35a7`, confirmed from API and upload log.

Independent readback now checks exact ZIP bytes, all 1,007 targets and the full 2,963-key campaign inventory, separating active citation candidates, deleted/duplicate entries, variants and DOI disagreement. No repeated registry queries, historical citation overwrite or automatic clearance. The resulting inventory is a citation aid, not historical record-level attribution or a new data release.

## Independent readback and close-out — 9 December 2026

[Run 48145315722](https://github.com/zuizui0223/island-B/actions/runs/48145315722), job 147757598767, exact head `608f832b8e535c1b8cdc6660ecf8f9522fe6ce0b`, completed successfully. It downloaded both original ZIPs, verified their SHA256 and CRC, authenticated the exact 1,007 target rows and recomputed every coverage and license count, without any new registry requests. The [final 2,963-key candidate inventory](https://github.com/zuizui0223/island-B/actions/runs/48145315722/artifacts/16205804209) has SHA256 `5ab29ba9c0154a117c5ed1cd60338d72bdf4a70b7c2f1e100859cb6973e3a479` (API metadata and upload log agree; this new output ZIP itself is not independently downloaded).

| Disposition | Unique dataset keys |
| --- | ---: |
| Historical unique observed citation | 1,956 |
| Exact-identity current citation candidate, no deleted/duplicate flag | 1,001 |
| Exact-identity current candidate, deleted and duplicate-designated | 2 |
| Historical variants, current citation differs from all observed variants | 3 |
| Current DOI disagreement, hold | 1 |
| Total | 2,963 |

The two deleted and two duplicate flags concern the same two keys. Their historical citations and identities are not replaced by the successor. One dataset's historical DOI is 10.15468/9835rq and current registry DOI is 10.1093/aob/mcag164; a direct public landing-page check was unavailable, so the disagreement remains explicitly held. Preserve all historical citation variants. The 1,003 matched current citations are candidates, not certified historical texts. The six exception keys are preserved separately in the final output. [Machine-readable aggregate receipt](../provenance/GBIF_REGISTRY_READBACK_20261209.json).

**Decision:** acquisition campaign citation recovery is closed at the demonstrated level (2,963 historical DOI identities, 2,959 keys with historical or exact-identity current citation candidates, including the two status-review keys; three additional keys have historical variants). No further full registry census or repeat archive audit is required. This does not certify Article B-specific retained-record attribution, original historical license terms, source rights, reviewer access or submission readiness. The next substantive gate is original floral-trait source selection and usable evidence custody; the scientific manuscript and estimates remain unchanged.
