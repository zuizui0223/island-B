# DoPI original-source review and fixed-cohort feasibility — 6 December 2026

## Decision

The fixed 37-group candidate cohort cannot meet the existing 30-group minimum for a **broad-community direct-flower-visitation** analysis after original-source methods are considered. Seven distinct, nonempty selected reference keys have restricted visitor sampling, and one further key builds links from pollen evidence. Therefore at least eight different fixed groups fail a necessary method/scope condition, leaving **at most 29 potentially eligible groups**.

This is a post-intake necessary-condition bound. It is not an estimated ecological effect, an exact retained-group count, a claim that the residual groups are complete webs, or a finding about all of DoPI. Restricted-visitor studies may answer a different, explicitly defined question. The methods review does not change the original numerical gates.

## Review coverage

| Review item | Reference-key count |
|---|---:|
| Selected keys screened | 20 |
| Methods inspected in original-paper full text | 15 |
| Official monitoring protocol inspected | 1 |
| Database-wide Methods inspected | 1 |
| Target article available only to abstract level | 3 |
| Confirmed necessary-condition failures used in the bound | 8 |
| Of these: restricted visitor sampling | 7 |
| Of these: pollen-derived links | 1 |

The three abstract-only records are retained as unresolved; their field-collection scope is not inferred from their titles or analysis scope. The database-wide review does not adjudicate its underlying unpublished studies. A supplement's contents and headings were partially inspected for one source; this is not a full supplement validation. Source-key counts are not independent-study counts.

The private review records method, plant/visitor scope, sampling unit and effort, floral background, reuse, exact evidence locators and access limitations for every selected key. Identifying references and source-by-source assessments are withheld from this public report under the [authorized review protocol](DOPI_ORIGINAL_SOURCE_REVIEW_PROTOCOL_20261206.md).

## Why the upper bound is sufficient

The authenticated extraction constructs each fixed group as `(reference_key, coordinate, event_year)`. Its 20 selected reference keys are exactly the projection of the 37 fixed groups onto the first component. Consequently:

1. Every selected reference key contributes at least one fixed group.
2. Group sets belonging to different reference keys are disjoint.
3. Each of the eight reviewed scope/method failures applies to the relevant imported source as a whole, so it removes at least one different fixed group.

For the set E of these eight reference keys, let G_r denote the fixed groups attached to r. Then:

`potentially eligible fixed groups <= 37 - sum(|G_r| for r in E) <= 37 - 8 = 29 < 30.`

No protected membership table is needed for this lower bound on exclusions. Actual exclusions may exceed eight, and further sampling or dependence requirements may reduce the remainder. In particular, there is no claim that 29 groups are retained or adequate.

A potential source-context ambiguity was checked against the complete, pinned public publisher file: the relevant compilation's imported records all belong to its original-data context, rather than the separate external comparison section of its paper. The pollen-source method labels were also checked for agreement with the original paper. These checks used public data only, without loading the protected trait roster or candidate membership.

## Relation to the earlier numerical screens

| Screen | Group support | Interpretation |
|---|---:|---|
| Original positive-evidence candidate cohort | 37 | Frozen starting universe |
| Declared DO plus all/all metadata | 23 | Observed metadata-screen count; nine rare-profile carriers |
| Original-source necessary-condition bound within the 37 | <=29 | Most favorable upper bound, before further completeness or independence checks |

The 23-group metadata frame remains below its fixed 30-group and 10-rare-carrier minima. The new <=29 result also rules out the broader fixed 37-group universe under the stated broad-community direct-visitation requirement, even if every other uncertain group is counted favorably. These two rows represent different screens and must not be presented as successive actual retention counts.

## Evidence limitations and implications

Original-source reading identified three recurring issues: bibliography identifiers can pool studies or refer to reused sampling campaigns; some interaction tables omit present-but-unvisited plants; and within-source protocols or observation effort can differ. Accordingly, a citation DOI does not certify independence, positive interaction rows do not establish a complete floral background, and a shared site or nearby coordinate does not establish a shared sampling unit. Detailed evidence and remaining ambiguities are preserved in the private ledger.

The earlier exact DoPI–EuPPollNet join remains empty. Nearby same-year records and shared links were not promoted to approximate site matches. No individual candidate unit was newly admitted, no trait or origin label was changed, and no ecological effect was fitted.

## Verification and disposition

- Bibliography-only extraction: [source commit 0f670e1](https://github.com/zuizui0223/island/commit/0f670e1c44d0cb3c67028a9567e18da46da94ec5), successful [run 47648636272](https://github.com/zuizui0223/island/actions/runs/47648636272).
- The extraction replayed the frozen raw/strict/unique accounting, fixed 37 groups, 20 reference keys and cohort digest. The encrypted archive's ZIP checksum, CRC, envelope integrity and narrow two-field schema were verified before reading.
- The mathematical bound received an independent review; original-method evidence and the ambiguous compilation context were checked before fixing the eight-key exclusion set.
- [Anonymous machine-readable receipt](DOPI_ORIGINAL_SOURCE_REVIEW_AGGREGATE_20261206.json) records counts, fixed pins and private-deliverable digests without selected source identities.
- Prior [candidate-screen results](DOPI_CANDIDATE_SOURCE_REVIEW_RESULT_20261206.md) and [complete diagnostic receipt](DOPI_EUPPOLLNET_READBACK_DIAGNOSTIC_20261206.json) remain unchanged.

**Close this fixed-cohort, broad-community direct-visitation feasibility branch as insufficient support.** Obtaining the remaining three full texts or repeatedly tuning this same cohort cannot overturn the 29-group upper bound. Reopening requires materially different eligible source data/cohort or a separately specified restricted-taxon question, not weaker gates. Missing full texts, underlying-study provenance and exact effort remain documented limitations, not inferred facts. Both review PRs remain draft and unmerged.
