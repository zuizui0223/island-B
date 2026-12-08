# Article B historical GBIF acquisition attribution — 7 December 2026

## Result and source ancestry

The complete original acquisition campaign comprises 103 occurrence downloads; its DOI list is identical to the Chapter 1 / Article A acquisition roster. [Complete campaign DOI addendum](../provenance/GBIF_ACQUISITION_DOIS_20261207.csv) contains the entire public acquisition citation universe, without selected-cohort, island, species, block or occurrence identifiers. It is a citation addendum, not a new derived dataset or a record-level rights determination.

The canonical workflow [32845980788](https://github.com/zuizui0223/island/actions/runs/32845980788) at `660036d934045a885fc129fb8209385de080e4b5` uses the historical occurrence table and attaches the floristic-status ledger. The source job verified that commit, seven historical Git blobs, the Article A table at `0d3ee7ea108d7c5da2726228e5d030780df25544`, the progressive archive SHA256 and all five frozen B member hashes.

| Check | Result |
|---|---:|
| Collected downloads / unique keys / unique DOIs | 103 / 103 / 103 |
| Shared Article A download keys | 103 |
| Exact equality of DOI, block, archive SHA256, collection status, source-row count and retained-row count | 103/103 for each field |
| Campaign source rows / retained rows | 120,388,699 / 112,532,433 |
| Historical normalized incidence pairs | 1,039,757 |
| Exact shared pairs with frozen canonical status flora | 1,039,757 |
| Pairs exclusive to either table | 0 / 0 |
| Historical incidence islands / species | 4,505 / 115,328 |
| B focal pairs traced | 81,635 / 81,635 |
| B focal islands / distinct focal species | 928 / 2,135 |
| B summed per-pair record counts / reported distinct-ID counts | 17,583,352 / 17,583,352 |

The 2,234-species floral reference differs from the 2,135 distinct species in the 928 focal island rosters. Per-pair count sums are inherited aggregates, not a new global deduplication or independent observations.

## Failure and correction

Initial run [47736593482](https://github.com/zuizui0223/island/actions/runs/47736593482) passed authentication and fixtures but failed at a collection-summary denominator assertion. The historical producer counts islands in the observation-effort table and species as rows in the taxa table, not incidence richness. The corrected run checks the exact pinned effort and taxa tables: 4,549 effort islands, 44 effort-only islands, zero incidence-only islands; 115,328 taxa rows with identical species sets. All manifest denominators are reproduced. Pair comparison and B selection remain unchanged. No inference of ecological absence on effort-only islands.

[Successful run 47754491441](https://github.com/zuizui0223/island/actions/runs/47754491441), job 146414638479, [commit 10147bf](https://github.com/zuizui0223/island/commit/10147bf4a0cb876208be50e2116d431c68856bee). [Anonymous aggregate](HISTORICAL_GBIF_ATTRIBUTION_AGGREGATE_20261207.json). Artifact 16031483577, 1,980 bytes, reported SHA256 `8c021d0461a3d7a1974cfd2bc89be1c8038617f78618777ee9b6ca44cb8e9143`. JSON parsed from successful stdout; ZIP bytes not independently downloaded.

## Citation and release boundary

[GBIF citation guidance](https://www.gbif.org/citation-guidelines) recommends a supplement/addendum for multiple downloads. The acquisition-wide DOI roster is ready for author review. The exact minimal B-only download subset and contributing dataset counts are not recovered: the pinned incidence CSV lacks individual GBIF IDs, dataset keys, download keys, DOI and license fields. No derived-dataset DOI or source-specific permission is inferred. [JBI guidance](https://onlinelibrary.wiley.com/page/journal/13652699/homepage/forauthors.html) requires underlying data and code access for peer review, with public archival at publication and limited exceptions; this aggregate package does not establish lawful reviewer access.

No new biological fit, label, data release, permission or DOI. Both PRs remain draft/unmerged. Preserve all adverse primary results, native-status limits and visitor-calibration failures. Do not repeat the successful incidence and campaign joins. Original atomic evidence, island-origin lineage, record-level attribution and lawful reviewer access remain open.
