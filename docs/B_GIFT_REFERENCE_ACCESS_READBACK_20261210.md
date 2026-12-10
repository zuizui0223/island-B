# Article B — GIFT 3.2 primary-reference and access-flag inventory (10 December 2026)

## Scope and execution

Owner-local audit of the historical mainland donor frame, not a new checklist acquisition or fit. The original archive was restored from the preserved owner-only split backup; both part digests, combined original SHA256, ZIP CRC, all five frozen inputs and two additional list/manifest member SHA256 digests verified. The 2,234-species reference, 928 eligible islands, 81,635 focal pairs, 4,640 five-donor assignments, 300 assigned source entities, 321 lists and 36,689 donor carrier rows reproduce the original scope. Carrier rows are list-by-characterized-species records, not independent observations or counts of actual retained records in each matched draw.

The public GIFT 3.2 lists and references endpoints were fetched without submitting focal IDs, restricted API credentials, or private source rows. [Source transport run 48484649942](https://github.com/zuizui0223/island/actions/runs/48484649942) succeeded at [commit 6a51bc0](https://github.com/zuizui0223/island/commit/6a51bc048d0abfacc8bcfbb929d47219e6bd23cc). Its one-day artifact 16372390785 contained only the complete public list/reference metadata field projection and a transport manifest; no species-level records or selected bibliography. Actual downloaded archive SHA256 2692aab1dcf57a6f48a1e140c1fd0ec3cb78566f33041681014856dcb806d2d1 and CRC verified; all projected file hashes/lengths matched. The two raw provider response digests reported at retrieval are identical to the 6 December same-version receipt (3,859 list rows and 951 reference rows). Neither old raw response was present in the original private archive, so this is not proof of original historical citation or flag byte identity.

Initial exact string matching found one geographic-name whitespace difference, not an identifier difference. Re-applying the historical normalization (trim text and canonicalize numeric IDs) restored all 321 extended matches: list, entity, reference, taxon IDs, type, subset and region name. All 321 lists join a unique bibliography at the exact reference/taxon key, and all 36,689 carrier rows join the matched list/entity keys. The underlying rows stay private.

## Result

| Scope | Count | Current version-specific flag 0 | Flag 1 |
|---|---:|---:|---:|
| Historical donor reference IDs | 74 | 74 | 0 |
| Historical donor list IDs | 321 | 321 | 0 |
| Historical donor carrier rows, reference and list flags separately | 36,689 | 36,689 | 0 |

Reference/list flag disagreements: zero. There are 72 distinct normalized bibliography texts across the 74 IDs. Two identical-text groups contain two IDs each; keep all four IDs until primary-reference identity is checked (do not count them as four independent references or delete one silently). Source types: 41 checklists, 25 species databases, two catalogues, two floras, two reports, one account, one red list. A literal URL occurs in 26 reference texts; no DOI token of the tested pattern occurs in the 74 citation strings. This is not proof of DOI absence.

The [official GIFT access and citation guidance](https://gift.uni-goettingen.de/about), [reference metadata dictionary](https://biogeomacro.github.io/GIFT/reference/GIFT_references.html) and [package paper](https://doi.org/10.1111/2041-210X.14213) distinguish restricted access and the obligation to cite all primary sources. Restricted contributors require permission; the selected reference and list metadata currently contain no restricted flags. **No specific source licence or onward redistribution permission was established.** The current metadata cannot establish the historical flag values, a licence for derived records, the legal sufficiency of controlled reviewer computation, or native-status evidence. The R package licence does not license its underlying checklist sources.

## Private author-review deliverable and public receipt

The owner-local CSV contains 74 reference IDs, normalized same-version bibliography texts, both flag summaries, list and carrier counts per reference, source types, duplicate-text markers and unverified citation/rights/access statuses. SHA256 55cdee0f496787398cdd8e79c3b79fab88ffeae29c051e90157745373c5232e5 (21,456 bytes). It contains no list IDs, region names from the analysis join, species or occurrence records. Bibliographic text itself can contain place names as part of a title. Provided privately for author review, not committed, not a release or final bibliography. The 74-ID selection is retained separately from public metadata; do not assume 72 independent primary publications.

[Executed audit script](../analysis/source_audit/audit_b_gift_reference_access_20261210.py) SHA256 f0aa50db2ace847e6413a3f4c2b5e2025f37bf86646e9e72f2835c8b57c02b59 and [exact aggregate receipt](../provenance/B_GIFT_REFERENCE_ACCESS_READBACK_20261210.json) SHA256 e30bc56f6fad7cb876e560c937946a588ea075fe572f86d3114be53cfdefa752. Actual owner-local execution succeeded. Only non-identifying aggregate counts/digests and code committed. Primary-source review, citation deduplication and applicable provider rights remain open; the donor reference candidate inventory and current flag check are complete. This does not cover historical island-origin sources or other GIFT analyses with different source pools.

## Provider query addendum (draft, not sent)

Dear GIFT team,

Our separate Article B uses a historically frozen GIFT 3.2 mainland comparison frame. We have reconciled 321 historical donor lists to 74 reference IDs and retrieved their corresponding citation metadata. Both the currently retrieved 3.2 list and reference flags are 0 throughout this historical donor subset. We will retain the primary references and database-version citation.

Could you advise whether the intended publication of aggregate comparisons, authorized controlled reviewer computation with exact source inputs, and any release of derived species-by-source tables require separate provider permissions or have other applicable terms? We would also appreciate guidance on how to cite apparent duplicate bibliography records with distinct reference IDs, and how to document any historical version limitations. Our historical island-origin sources are being audited separately. We will not distribute source rows or assume permission from a public-access flag.

[Corresponding author and institutional custodian — confirm before sending.]

No correspondence, provider permission, editor approval, new biological result, source release, manuscript change or submission. The next action is primary-reference/citation review and an author-approved scope-specific access decision, not another full GIFT metadata census.
