# Article B: public GBIF dataset-contribution metadata audit (8 December 2026)

## Scope and decision
The 103 original acquisition DOIs and 81,635/81,635 focal island–species pairs are already traced ([prior result](../evidence/HISTORICAL_GBIF_ATTRIBUTION_RESULT_20261207.md)). Do not repeat that protected join. New work queries only the public metadata of these existing downloads, using the DOI route and paginated dataset-usage endpoint. No raw occurrence download, new GBIF request, selected species/island identifiers, protected inputs, private archives or biological refit. No DOI minting, rights clearance, or deposit.

Official technical reference: https://techdocs.gbif.org/en/openapi/v1/occurrence . The dataset-usage model records historical title, DOI, citation and the contribution count for the download (https://gbif.github.io/gbif-api/apidocs/org/gbif/api/model/registry/DatasetOccurrenceDownloadUsage.html). Attribution and publisher-specific licensing requirements remain governed by https://www.gbif.org/terms/data-user and https://www.gbif.org/citation-guidelines .

The collector requires the exact 103-DOI roster, authenticates DOI-to-download identity, walks the dataset list to exhaustion, rejects duplicates and inconsistent pagination, and records missing citations/DOIs and count discrepancies. The CSV contains only allowlisted public dataset-level fields. Each failed download is retained in the receipt. No incomplete batch is called complete. The counts are acquisition-campaign counts, not deduplicated occurrence counts, B-only contributions or a historical license inventory.

## Run
The branch-scoped workflow first runs synthetic fixtures, then executes the collector against the public API. Outputs: `download_dataset_citations.csv`, `audit_receipt.json`. Results must be verified against the original roster and workflow receipt before integration. If public metadata is unavailable, retain the failure rather than guessing attribution.

## Next decision
Once a successful campaign census is available, reconcile the campaign total against the historical collection summary and distinguish missing citation metadata from source-record provenance. Article B's compact incidence table lacks original dataset and record keys. Campaign-level attribution does not solve that missing join and does not justify a B-specific derived dataset DOI or redistribution. A separate, authorized custody operation would require the exact retained occurrence mapping and original record-level license data.

The trait ledger remains a separate gate: original selected-observation identity and B-cell redistribution rights are not certified. No generic re-scan of previously audited packages. Reopen only on new authenticated baseline/dispatch evidence or the exact selected ledger. GIFT primary references and origin-specific permissions remain a distinct gate. The approved editorial wording and numerical results are unchanged.
