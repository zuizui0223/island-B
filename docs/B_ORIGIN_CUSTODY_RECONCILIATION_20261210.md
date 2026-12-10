# Article B — full-universe origin custody reconciliation gate (10 December 2026)

Follow-up to the [completed focal provenance-loss audit](B_ORIGIN_PROVENANCE_LOSS_20261210.md) at `be733ebf81187fad7da8b7a1f50aa386a39f91bd`. This adds a full canonical-universe recovery denominator and an executable recovered-ledger reconciliation test. It does not reopen the completed focal census or certify a new primary origin record.

## Why the full-roster check is appropriate

The historical GIFT matcher commit [4f29802](https://github.com/zuizui0223/island/tree/4f298029ce83a1a8c8573f7db48d3a54878aa0d6) and canonical context commit [660036d](https://github.com/zuizui0223/island/tree/660036d934045a885fc129fb8209385de080e4b5) contain the identical tracked GBIF occurrence input `data/v2/staging/gbif/collected/island_species_occurrences.csv.gz`, Git blob `d311557334579a7efbef838cc01f927339d16f77`, 11,173,616 bytes (both complete recursive tree API responses). This checks Git source identity, not the original GIFT or WCVP artifact bytes. The historical matcher restricts status-ledger rows to frozen incidence memberships. The canonical stage reuses that incidence input. Thus require the entire matched compact roster to reconcile before treating a recovered resolved ledger as a candidate for the original execution, rather than silently accepting a convenient subset of B. A full match is necessary, not sufficient proof of historical source identity.

Actual owner-local execution checked the preserved combined ZIP SHA256 and CRC and all five frozen input member hashes. The preceding focal census reproduces. All 297 CSV headers were inspected for the six explicit island-status provenance fields (status_reference, status_evidence_id, gift_status_references, origin_conflict, endemism_basis and endemism_scope); none was present. This narrower field test is consistent with the previous broader header audit, not evidence that no external copy exists.

| Scope | All incidence pairs | Matched compact status rows | Documented native | Documented introduced | Matched but unresolved | No matched status row |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Complete canonical incidence frame | 1,039,757 | 198,559 | 150,531 | 19,442 | 28,586 | 841,198 |
| Article B focal frame | 81,635 | 12,446 | 7,536 | 2,354 | 2,556 | 69,189 |

The full frame contains 4,505 islands and 115,328 species; 426 islands have a matched status row, 425 a recorded native/introduced label. The focal frame contains 928 islands and 2,135 distinct carried species, of which 179 islands have a matched status row and 178 a recorded origin label. All 198,559 full-frame and 12,446 focal matched pairs have exactly one already-collapsed status row. All compact conflict flags are false. Under the original GIFT classified-origin collapse, an upstream conflict between explicit native and introduced source rows can occur only in the corresponding matched-unresolved set; bounds are 0–28,586 for the full frame and 0–2,556 for B. They are logical bounds on that historical cross-source conflict flag, not measured conflicts, confidence intervals, or limits on contradictory later evidence. WCVP does not supply new literal island origin under that historical resolver.

## Executable recovery gate

[Owner-local verifier](../analysis/source_audit/audit_b_origin_custody_20261210.py), Git blob `62b908cdc1abba45d35871a3db758a0282364cf1`, SHA256 `be8ac05e6fe7e0a526c6efbe38788518fc560f2db010321813ec0b4bfa9573cc`. [Executed aggregate](../provenance/B_ORIGIN_CUSTODY_RECONCILIATION_20261210.json), Git blob `bf7f13558679dbf728a012d8454551c6edd23a4b`, SHA256 `b832aeb7a0302ec3f9dc556c8a1d22fb810838e158fb4485c7e080cbe9a99d68`.

The executed original-archive census passed. The new optional reconciliation procedure first requires a separately authenticated custodian-supplied resolved ledger digest and exact full matched pair roster. It then compares origin, endemic category and source label without changing any value, counts recovered cross-source conflict flags and checks the syntax of all original joined reference tokens. If the separately authenticated raw GIFT source ledger is also present, the validator independently reimplements the pinned origin-collapse/reference-union rules and compares the raw-to-resolved origin, conflict, joined reference and GIFT endemic/nonendemic claims. A synthetic fixture with two opposite classified source rows verifies that a lost conflict can be recovered; a deliberately mismatching recovered origin is rejected. These are fixtures for the new implementation, not an empirical run against the missing ledgers or a claim of byte-identical execution of the old code. Syntactically valid reference identifiers are not proof of correct primary citations, source rights or version. The supplied digests must come from an independently trusted receipt; a self-generated digest or a modern concordant ledger does not establish original identity.

```sh
python analysis/source_audit/audit_b_origin_custody_20261210.py --test-only
python analysis/source_audit/audit_b_origin_custody_20261210.py \
 --authorized-local-inputs --archive /private/original.zip \
 --resolved /private/resolved_floristic_status_ledger.csv.gz \
 --resolved-sha256 <trusted-original-member-digest> \
 --raw /private/gift_floristic_status_ledger.csv.gz \
 --raw-sha256 <trusted-original-member-digest> \
 --output /private/origin_reconciliation.json
```

Omit both raw arguments if only the resolved intermediate is available; this checks the reference union, not the original source-specific rows. Without either recovered ledger, omit all four optional arguments for the archive-only census. Run authorized local data outside the repository; the script refuses empirical execution in GitHub Actions. No row identifiers are emitted. The previous 12,446-row private recovery queue remains the relevant focal key inventory.

## Decision and unresolved input

The exact upstream GIFT and WCVP status artifacts are still unavailable (the two corresponding historical job-log endpoints return HTTP 410); the previous bounded Drive and artifact inventory search did not recover a copy. The current local public GIFT endpoint request failed DNS resolution. No original source ledger or independent new origin observation was retrieved. Previous targeted Caribbean and other external source results are retained, not repeated or treated as the original source. Do not run another identical source-availability or denominator audit. The remaining historical task requires a custodian-held copy of the original resolved and preferably raw GIFT ledger. If none can be found, disclose the non-identifiability and retain separate new-source corroboration and permission requirements. No source rights, status adoption, native support-gate change, refit, manuscript change or submission.

## 10 December — new A-Islands origin corroboration executed

[New-source audit](B_A_ISLANDS_CORROBORATION_20261210.md) and [aggregate](../provenance/B_A_ISLANDS_CORROBORATION_20261210.json): actual public version 1.0 (CC BY 4.0) bytes and rebuilt public GSHHG geometry authenticated; seven focal islands matched. Standardized name exact: 189 explicit pairs, 127 agreements, nine disagreements, 53 new candidates. Strict original + standardized binomial exact: 66 explicit pairs, 57 agreements, no disagreement, nine new candidates (four native, five introduced; only one tropical). No original-source identity or independence certified, no new labels, native support-gate change, fit or rights clearance. Prior frozen results remain intact.
