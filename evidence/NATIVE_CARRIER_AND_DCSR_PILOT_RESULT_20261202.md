# Native trait carrier and DCSR API pilot — 2 December 2026

[Run 46866395050](https://github.com/zuizui0223/island/actions/runs/46866395050), source commit 93c61b1d6a34a712f9f4c5ea98d03ba3f82508; both protected carrier and public API jobs SUCCESS. Protocol frozen in B 68f4af2a752ff0f8e21798a8b6ed52c6d3bcd9f6. Both ZIPs independently downloaded, metadata SHA256 and CRC verified.

| Receipt | Artifact | ZIP SHA256 | Inner JSON SHA256 |
|---|---|---|---|
| Complete-checklist carrier and Caribbean concordance | 15596137489 | bd37d1902366f55a391b54a2d7e8002b33aa2822847904b2820dd834b0fc78c6 | 30b72e011aa9dcbfc208efeea29516523b6e5e7da72e62ccfec6f20e84b9daf6 |
| DCSR bounded public API | 15594449992 | bdb836179e258cee5f385bfcdaa000d7f12eaffe2d9122538c14d8be9615fc15 | ec60e640290abc3e740c72446a1c77089f7f1bd6091ba5280aa4cdf0e9696c7d |

## Native trait-carrier opportunity

All five original protected input digests, 928 eligible islands, 2,234 complete Direct species, 81,635 original island-species rows, exact provider hashes and six mapped Hawaii polygons verified. Entire **accepted, filtered** provider checklist (not just original GBIF-derived roster), same exact-name and flag/rank gates as preceding audit.

| Candidate scope | Provider island-species rows | In global complete Direct reference | In original local Direct roster | Missing only local roster | Absent from global complete reference | Pooled complete-carrier % | Median island carrier % |
|---|---:|---:|---:|---:|---:|---:|---:|
| Single-island endemic (strict) | 495 | 2 | 2 | 0 | 493 | 0.404 | 0.000 |
| Archipelago-native and island-present, incl. strict | 2,401 | 36 | 35 | 1 | 2,365 | 1.499 | 1.352 |
| Introduced naturalized | 4,051 | 330 | 285 | 45 | 3,721 | 8.146 | 8.578 |

Denominator = retained checklist island×species records, not all native species. Counts repeat taxa across islands; pooled proportions are descriptive and not independent trials. Naturalized carrier proportion is 5.43 times archipelago-native-present (not a hypothesis-tested ratio). The strict endemic subset is included in the inclusive native row. The 36 global carriers correspond to median six genera per island, zero of six islands with at least 10 or 15 carrier genera. Naturalized median 49.5 globally characterized genera and 43.5 original local, all six pass n10/n15 carrier-genus opportunity. The inclusive native tier still is not literal island nativeness. Adding all eligible external checklist records without new traits would yield only one additional native-present complete carrier row, and no newly eligible Hawaiian n10/n15 island. Thus lack of complete native phenotype carriers, not merely missing island checklists or status, is a major practical limitation in Hawaii. This does not establish a general tropical coverage difference or absence of any partial trait evidence. Do not infer unobserved phenotype states, collapse multistate, or alter frozen reference.

Original full Direct ledger audit (local source archive, not a new external fit): 132,288 ledger rows, 62,360 species; three-axis direct high/medium rows are colour 22,313/17,368, form 4,630/5,224, symmetry 3,831/28,839. Counts include multi-state and other noncomplete entries, and are not unique complete taxa. Next calculate partial high/medium single-state carrier support specifically on mapped native checklist names, rather than extrapolate these global totals.

## Caribbean tree botanical-country provenance

The native_to_botanical_countries field contains commas in 1,678 of 3,442 records, zero semicolons/pipes. Exact comma-token matching reproduced every positive marker for Cuba (1,528), Jamaica (763), Aruba (61) and no disagreements there. Eight other fixed island-named columns have positive markers absent under those exact tokens: Barbados 116, Bonaire 57, Curacao 73, Dominica 264, Montserrat 176, Saba 76, Sint Eustatius 91, St. Lucia 243. These may reflect finer geographic evidence, aliases, or the broader botanical-country grouping; marker derivation and actual origin at the physical island remain unverified. Do not infer either independence or error, and do not promote blank to nonnative. Review underlying reference and exact regional codebook before an individual-island join.

## DCSR official source audit

[Access](https://www.dutchcaribbeanspecies.org/content/access-data), [per-island status definitions](https://www.dutchcaribbeanspecies.org/content/presence-and-distribution-information), [NBA API documentation](https://docs.biodiversitydata.nl/en/latest/doc-spec-services/taxon/). A bounded source-wide public query returned HTTP 200 and totalSize=2,197 Plantae DCSR records; 20 parsed. Metadata HTTP 200. Separate count HTTP 406 (requested application/json); query totalSize is available. All 20 have accepted-name components and taxonRank. Seven contain occurrenceStatusVerbatim, but the observed values are general indigenous/introduced status to be determined, or incidental introduction without reproduction; no per-island status field appeared in the sample. A 20-record sample is insufficient to conclude there is no such field anywhere in the dataset. The next full-source query (2,197 within documented 10,000 cap) should inspect all status fields and, if unavailable, use the documented island/status-filtered export or request a custom export. No provider contact sent, no user roster sent, no raw data or candidate origin labels promoted.

## Decision

The verified candidate matching did not improve the original 36-island tropical native-support gate; do not spend additional effort on Hawaiian status labels alone. Prioritize true partial-trait gaps of native carriers, and independent per-island origin evidence where existing carriers are sufficient. This is an acquisition diagnostic; no new effect estimate or independent biological validation, no original primary rescue, no source-specific publication/redistribution clearance.
