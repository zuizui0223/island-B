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
