# Current work state — 6 December 2026

## Main objective

Determine whether DoPI v2 supplies comparable local visitation networks for an Article B rare-floral-profile test. The source-method and source-key diagnostic stage is now complete; original-study protocol adjudication is the remaining substantive stage.

## Completed and verified

1. Recovered the unchanged public DoPI v2 CSV through authenticated GloBI raw-source provenance after Zenodo HTTP 504 failures. A public publisher-only cache is available for reuse; original byte count, MD5 and SHA256 remain fixed.
2. Reproduced the 37 original candidate groups. Methods: 35 DO, two PA. All/all's 25 groups are a verified subset of 37. DO plus all/all gives 23 groups, 11 reference keys, 65 plants, nine rare-profile carriers and seven rare profiles: below the fixed 30-group/10-rare-carrier minima. Concordant DO/all/all gives six groups.
3. Diagnosed the EuPPollNet empty exact-key join. Nine groups/four references share DOI; seven have the same event year and a nearest eligible unit within 100 m. All seven have some same-DOI/year shared links, and one has containment within a single eligible unit irrespective of location. Numeric coordinates match exactly for none; two lack a common year. No exact-key loss arose through eligibility filtering. This is not independent replication or a verified approximate site match.
4. Independently verified both anonymous output ZIPs, CRCs, JSON hashes and successful stdout equality. The diagnostic preserved the entire previous result including all 24 panels. Both PRs remain draft/unmerged.

## Evidence and current code

- [Result and interpretation](../evidence/DOPI_CANDIDATE_SOURCE_REVIEW_RESULT_20261206.md).
- [Initial complete aggregate](../evidence/DOPI_CANDIDATE_SOURCE_REVIEW_AGGREGATE_20261206.json) and [complete diagnostic receipt](../evidence/DOPI_EUPPOLLNET_READBACK_DIAGNOSTIC_20261206.json).
- [Dated protocol and recovery history](../evidence/DOPI_CANDIDATE_SOURCE_REVIEW_PROTOCOL_20261206.md).
- Current computation: [island commit bb57475](https://github.com/zuizui0223/island/commit/bb57475dedbd1a733c0ba8791fd22fc9d7cc0117); successful [run 47645519680](https://github.com/zuizui0223/island/actions/runs/47645519680). Prior successful methods screen: [47644471035](https://github.com/zuizui0223/island/actions/runs/47644471035).

## Input needed for the next stage

The 20 selected reference keys remain under the existing source-custody boundary. No private queue or selected bibliography has been exported. Original candidate-study protocols reviewed = zero; complete local webs validated = false; ecological effects estimated = zero.

The narrow next access decision is whether the **authors, year, title and DOI of those 20 selected reference keys** may be used in the private conversation for original-paper review, without exporting taxa, coordinates, candidate membership rows or underlying trait records. An already authorized private review workspace is an alternative. Once an appropriate review context is available, inspect sampling units/periods, taxon scope, plant background, effort and source duplication before deciding admissibility. This document does not grant that access.

## Later

The manuscript's prior failed five-genus primary and actual native-support limitations remain unchanged. No further parameter variants or ecological fits are warranted from the present metadata alone. Do not merge either draft PR or publish protected source material.
