# v107.1 implementation audit (no co-occurrence outcomes inspected)

The original acquisition run 52074932378 used accession IDs when strain or isolate
metadata was missing and also accepted clone IDs. These cannot establish two
distinct strains. It also capped searches at 4,000 hits. The replacement collector
implements the already registered two-strain/isolate rule with conservative
deduplication across accessions, exact unique accepted binomial/synonym mapping
(or genus-only labels), complete paginated query counts and per-query provenance.
No host, no explicitly named strain/isolate, ambiguous taxon or identifier:
exclude. Neither sequence count nor clone count is a proxy for strain count.

The first stage exports source metadata, eligible host/partner counts,
a proposed union with the review table and SHA256 hashes. **No islands,
co-occurrence scores or model outcomes are consulted during collection.**
The candidate table must be reviewed and committed before triggering the
empirical test. All 145 registered targets remain unchanged. GIFT and new
GBIF pairs are the two fixed tests; no threshold is weakened.

The metadata establishes reported host associations, not experimentally
confirmed compatible nodulation or occurrence of the bacterium on the island.

The first audited run 52075992191 stopped before any result was collected:
NCBI history-key retrieval returned zero IDs for a 15-result query. The
retry uses direct-term ESearch pagination and batches ten query names in a
Boolean OR, the union of the same registered name searches. Require
unchanged counts and unique IDs across pages, then deduplicate across batches.

## Prespecified final analysis implementation

Before any new co-occurrence outcome is computed, verify all artifact hashes,
strain counts against the metadata ledger, query coverage, and recomputed
review+GenBank union using `freeze_candidate.py`. Commit the verified counts,
union and provenance manifest together; the final workflow triggers only on
that manifest. Do not accept a partial acquisition or no-source result.

The v106 covariates, co-occurrence residuals, 50 jointly eligible islands,
and 1,999 label permutations are unchanged. For the new GBIF pair test,
"new" means absent from the v105 review list, not a changed partner list for
an already-known genus. The old-old edges are excluded, with permutations
restricted within old/new genus strata to keep that pair estimand fixed.
The full GIFT union uses the original unrestricted genus-label permutation.
All-pair, GenBank-only, nod-gene-only and within-region analyses are secondary.
No coefficient is reported when rank or variation is inadequate.

Pin the island inputs and compare the original v106 baseline sample sizes and
rounded slope before classifying the new result. Report data drift as unresolved,
rather than claiming an independent result on an unverified changed cohort.
GIFT shares islands with the GBIF source and is not wholly spatially independent.
Classification is exactly the v107 rule: both main tests positive P<.05 =
main result consistent with partner sharing; one = supporting only; neither =
drop from claims. A support stop is unresolved, not evidence of no association.
