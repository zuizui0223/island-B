# Article B — review-access decision and author approval draft (10 December 2026)

**Author review only. No data release, external correspondence, permission or submission.** Keep the corrected manuscript and existing five figures frozen.

## Verified material versus restricted inputs

The standalone kit uses existing Git-pinned source, aggregate tables and local analysis code. All 24 numerical SI tables are exported as text-preserving CSVs. S1–S20 match archived reports, S22 matches its figure input, S23–S24 are regenerated from the sensitivity aggregate. S21 is checked against the previous manuscript, not independently regenerated from the held full 150 panels. The existing corrected Word/PDF archive remains separate. No new source or biological computation is claimed.

| Component | Established | Remaining decision |
|---|---|---|
| Original traits | 2,871 historical state/quality locator candidates among 6,702; historical-or-later atomic state/quality pointers 6,407 | Exact selected observations and source-specific access/rights not certified; no later substitute |
| Pladias | 1,588 matching atomic feature/state/quality candidates; six opportunistic current-page matches | Coordinate with A's unsent provider request; confirm exact feature/version and permitted scope |
| BIOLFLOR/FloraWeb | 80 form candidates; 61 state/quality; unrelated symmetry pointers excluded | Original raw snapshot not obtained; establish product/source and terms |
| GBIF | 103 downloads and 2,963 campaign dataset keys; 81,635 focal pairs traced | Retained-record dataset attribution and historical licence decisions; no derived DOI from campaign counts |
| GIFT | 321 donor lists linked to 74 references, version 3.2 | Primary references, historical island-origin identity and provider permissions |
| Prediction | S21/S22 summary and original panel hashes | Full 120 internal +30 external panels held in island; exact ancillary data and authorized access |

ER [author guidance](https://esj-journals.onlinelibrary.wiley.com/hub/journal/14401703/homepage/forauthors) and [Wiley policy](https://authors.wiley.com/author-resources/Journal-Authors/open-access/data-sharing-citation/data-sharing-policy.html) expect data sharing and require an availability statement explaining applicable restrictions. They do not establish that the present kit satisfies editorial requirements. [GBIF terms](https://www.gbif.org/terms/data-user) and [citation guidance](https://www.gbif.org/citation-guidelines), [GIFT access/citation](https://gift.uni-goettingen.de/about), and [Pladias access rules](https://pladias.org/en/homepage/rules) distinguish source attribution and permitted access. Public visibility is not a general licence.

## Proposed two-layer access (not established)

After author and code/data rights review, archive only approved aggregate/code materials in a permanent versioned repository. Keep immutable original inputs with the authorized custodian. If provider terms, institution and editor allow, controlled verification could use read-only inputs, the pinned entrypoints, separate outputs, scope-limited access and output review without uncontrolled downloads. The local runner's authorization flag is not permission. If exact data cannot be supplied, identify affected claims and state missing provenance explicitly; obtain editorial guidance rather than substitute newer data. No DOI or access invitation has been issued.

## Author decision

Confirm corresponding author, coauthors, participant/invitation status, contributions, funding, conflicts, AI-use disclosure and companion-paper disclosure. Approve the actual custodian and scope of any provider or editor inquiry; obtain component-specific code/data and reviewer-access permissions. Do not send private records as attachments. The former JBI-specific instructions are historical.

## Updated editorial inquiry (draft, not sent)

Dear Ecological Research Editorial Office and IB2026 Special Issue Editors,

We are preparing the Research Article “Joint trait structure and the representation of floral repertoires in island floras.” Could you confirm submission routing and any participant invitation requirements for the special issue?

Our study uses a frozen compilation of third-party occurrence, checklist and floral-trait records. We have prepared versioned code and aggregate evidence with source-linked supplementary tables. Some historical observation identities and provider-specific redistribution conditions remain unresolved. The original inputs remain with the project custodian; this preservation does not establish the right to share them. We are assessing controlled verification subject to provider and institutional approval.

Could you advise which materials must be accessible for review and publication, whether a documented restricted-access arrangement may be considered where legal terms preclude public distribution, and how to disclose remaining historical provenance limitations? We will not presume an exception or share restricted data without approval.

Sincerely,
[Corresponding author — confirm]

**Unsent.** No provider or editor permission has been obtained; no deposit or submission.

## Completed technical validation

The [standalone CI and independent readback](B_REVIEW_KIT_READBACK_20261210.md) passed and PR10 is merged. The author-review kit is available as the exact CI artifact; it is not an access grant or permanent data deposit. The permission and editor decision gates above remain open.

## 10 December — S21 source-level verification completed

[Original full prediction panel readback](B_PREDICTION_PANEL_READBACK_20261210.md) and [receipt](../provenance/B_PREDICTION_PANEL_READBACK_20261210.json): actual 120 internal +30 external panel CSVs recovered and authenticated in source custody; 88 fitted, 62 unsupported; all S21 and S22 rows and Figure 5 numerical source agree, plus 3,735 internal comparator arithmetic checks. No original biological refit or rights clearance. The immutable standalone kit alone still checks S21 against prior manuscript text; the additional owner-local verifier completes source-level coverage of all 24 SI tables. Full panel files remain held, not transferred; reviewer access and complete external nested semantics remain unresolved. No need to regenerate unchanged manuscript or kit.

## 10 December — GIFT mainland donor access-flag and bibliography inventory completed

[Actual source audit](B_GIFT_REFERENCE_ACCESS_READBACK_20261210.md) and [aggregate](../provenance/B_GIFT_REFERENCE_ACCESS_READBACK_20261210.json): 74 reference IDs, 321 lists and all 36,689 donor carrier rows join current public GIFT 3.2 metadata at the exact normalized keys. Both reference and list flags are 0; no disagreements. The 74 IDs have 72 distinct bibliography texts, including two duplicate-text pairs. A private author-review citation inventory was created, not transferred to Git. No historical flag/text identity or source-specific licence certified; no reviewer access or source release. Island-origin provenance remains separate.

## 10 December — island-origin provenance-loss boundary

[Actual archive and source-code audit](B_ORIGIN_PROVENANCE_LOSS_20261210.md) and [aggregate](../provenance/B_ORIGIN_PROVENANCE_LOSS_20261210.json): 12,446/81,635 focal pairs carry the original combined GIFT/WCVP source tag, including 9,890 known origins (7,536 native, 2,354 introduced) and 2,556 sourced-unresolved. 69,189 lack a matched status row; 749/928 islands have no such row. The resolved WCVP intermediate retained gift_status_references and origin_conflict; the subsequent canonical collapse drops these fields. Zero final conflicts cannot establish absence of upstream disagreement. Original source artifacts and logs unavailable; no matching backup recovered in the scoped checks. Private recovery queue 12,446 rows; no new original primary reference, rights or labels certified. Keep earlier current-source corroboration and native-support limitations separate.

## Follow-up — full-universe recovery gate executed

[Custody reconciliation verifier and result](B_ORIGIN_CUSTODY_RECONCILIATION_20261210.md). The original GIFT and canonical workflow commits use the identical GBIF occurrence Git blob. The full compact frame has 198,559 matched status pairs (28,586 sourced-unresolved), of which 12,446 belong to B. Archive census and synthetic conflict/rejected-mismatch checks passed. Optional full-roster and raw-to-resolved reconciliation are implemented, but actual original ledgers remain missing; no new original-source identities or rights. No additional same-source audit is justified without an authenticated new input.

## 10 December — new A-Islands origin corroboration executed

[New-source audit](B_A_ISLANDS_CORROBORATION_20261210.md) and [aggregate](../provenance/B_A_ISLANDS_CORROBORATION_20261210.json): actual public version 1.0 (CC BY 4.0) bytes and rebuilt public GSHHG geometry authenticated; seven focal islands matched. Standardized name exact: 189 explicit pairs, 127 agreements, nine disagreements, 53 new candidates. Strict original + standardized binomial exact: 66 explicit pairs, 57 agreements, no disagreement, nine new candidates (four native, five introduced; only one tropical). No original-source identity or independence certified, no new labels, native support-gate change, fit or rights clearance. Prior frozen results remain intact.

## 10 December — bounded A-Islands source-text case review completed

[18-case audit](B_A_ISLANDS_PRIMARY_REVIEW_20261210.md) and [aggregate](../provenance/B_A_ISLANDS_PRIMARY_REVIEW_20261210.json): exact previous 212-row queue reproduced. Four strict new candidates have explicit original island-list introduced codes; one local weed plus regional introduced corroboration; four native candidates have presence/regional-native support only. All nine broader discordances retain the same original binomial plus authorship. Six oppose the official Queensland introduced list (cited Stephens article unavailable); three original census codes indicate mixed or uncertain origin/establishment. No adoption, rights or fit. Source text obtained for 11/18; PDF page-image checks unsuccessful. Close this targeted review; do not claim zero taxonomic error or native gate passage.

## 10 December — administrative approval checkpoint

[Author approval and EOI routing](ER_AUTHOR_APPROVAL_CHECKPOINT_20261210.md) records privately reviewed participant evidence, the pre-submission EOI/office-contact requirement and unconfirmed EOI completion. The formal manuscript author/routing, source permissions and code licence remain open. A private EOI-ready memo and unsent provider inquiries were prepared; no external messages or form submission. Scientific target, manuscript and figures remain fixed.

## 10 December — actual claim-specific review minimization

[Origin-blind broad endpoint and standalone cluster replay](B_MINIMAL_REVIEW_REPLAY_20261210.md) · [aggregate](../provenance/B_MINIMAL_REVIEW_REPLAY_20261210.json). The original all-recorded genus-count radius-one n15 endpoint was actually recomputed using island incidence keys only (no island origin labels), preserving 927 matched slots. All 18 raw sets exact, 18 adjusted sets within the previously documented post-diagnosis tolerance (maximum 6.51e-7 proportions). A private 48,491-byte ordered cluster-vector capsule independently reconstructs all 36 point/interval sets without raw data; two deliberate corruption checks rejected. It is not verified anonymous or authorized for release. Mainland native donor lists and other original inputs are still required for full biological replay; native-frame and prediction claims retain their separate limitations. Original manuscript and author/EOI/permission gates unchanged.

## 10 December — structural disclosure and output-only gate completed

[Actual disclosure audit and output gate](B_CLUSTER_DISCLOSURE_20261210.md): with the two exact cluster memberships known, 77/874 reportable island coordinates are identifiable from the private cluster means (62 singleton-exposed, 15 additional). No actual individual values reconstructed. Graph/SVD agree and four synthetic fixtures pass. Do not distribute the vector capsule. The owner-local output gate verifies 36 numerical sets and emits only the already reported 12 regional estimate/interval sets, with exact summary equality and six negative tests rejected. This is not a deployed reviewer sandbox or rights clearance. Maintain source/author/editor approvals and disclose limitations; no further identical numerical audit required.

## 11 December — exact code approval scope and decision boundary

[Actual code/configuration inventory](B_CODE_APPROVAL_SCOPE_20261211.md) and [summary receipt](../provenance/B_CODE_APPROVAL_SCOPE_20261211.json): exact existing standalone kit verified, 180 files scoped, 151 original-blob matches, five mapped adaptations, 24 without separate source mapping. No licence selected or inferred; 16 direct dependency declarations, six unpinned. The completed disclosure/output-only audit is preserved. EOI status and author/provider/editor decisions are the next gates. Do not repeat technical audits absent materially new input. Original manuscript, SI, figures, target and scientific results unchanged.
