# Article B — colour/form state granularity and targeted present-day source review (9 December 2026)

## Scope and reproducibility

The prior broad retrieval diagnostic identified 219 cells without a qualifying historical locator or a later exact-state pointer. This audit examines the 175 colour and form cells (43 colour; 132 form) among them; the 44 symmetry cells are not revisited. The exact original private archive SHA256 b7d7f357d9d4d93062abc4671f27434725f6e0da07c48c1c574c2b601c64f999, all five frozen input member hashes, pinned historical producer scripts, and both later ledger member hashes were checked. The historical 2,871-cell locator tier was reconstructed solely to identify the complement. The atomic and snapshot representations are from the same source campaign, not independent data.

The [executed preparation script](../analysis/source_audit/prepare_colour_form_review.py) SHA256 2394ee782bd38878c82c51f415eca2433041892d75d25528504c57062b5e70bc, runs in the owner-local custody directory containing original.zip, historical/ and the authenticated producer scripts on PYTHONPATH. Set restrictive output permissions before running; it writes the private 175-row queue. An initial import module name typo was corrected before successful execution. The [executed aggregate script](../analysis/source_audit/summarize_b_colour_form_gaps.py) SHA256 e3ad27e8c6e136dd3db3b7048956a477e78c86df81891ef3396d8998ee80e941 checks exact unique keys, counts and manual review membership and writes only the [aggregate](../evidence/B_COLOUR_FORM_GAP_AGGREGATE_20261209.json) SHA256 d1cf7bf1bd38b2b145f132d0919d849500dd31e50b144f1abf26aaa60b4fa102. It does not automatically validate the contents of source pages. The eight-source observation receipt is manually reviewed, not an independent reviewer adjudication. Queue and observation file remain private.

The old eFloras Medium checkpoint was inspected: 24,298 candidate rows and 3,273 selected evidence rows, including 32 form rows and zero selected colour rows. None of the 32 selected form rows has a frozen focal species-trait match. Consequently that selected checkpoint is not an additional source for the focal colour/form cohort. This is not a raw-page retrieval or another claim of new accepted eFloras evidence.

## Measured data discrepancy

| Later representation status | Colour | Form |
| --- | ---: | ---: |
| Multistate includes frozen category | 40 | 0 |
| Different state, frozen category not included | 3 | 124 |
| No later key | 0 | 8 |
| Total | 43 | 132 |

The 40/43 colour disagreements involve a multistate value containing the original category in at least one later representation; not direct proof of correct primary colour or independent observation. All 124 form disagreements lack the frozen value in the later representations. The exact transition table in the aggregate shows that 67 form cells move to composite_head (51 from other_described and 16 from tubular); 67/124 = 54.0%. Other transitions include open_radial -> salverform (9), funnel_trumpet -> open_radial (6), tubular -> bell_campanulate (6), and other_described -> bilabiate (5). These are recorded-code transitions, not evolutionary transitions, adjudicated corrections, or proof that every discrepant cell has a scale-confounded measurement.

## Eight targeted current public source reviews

Purposive, not random or representative: all three colour cells with no later state containing the frozen colour, one colour cell whose later set includes the frozen colour, and four form cells representing missing later data, floret versus head, residual category versus head, and tubular versus papilionaceous. The private receipt records the actual species identities, page URLs, source treatment, observed text paraphrases and dispositions; the public register contains only aggregate classes. All eight source accounts contained relevant morphological descriptions. These are new current-source checks, not authenticated retrieval of the historical observation or proof of predominant colour.

- Two colour cases support the frozen colour without establishing exclusivity: a white perianth with greenish midveins, and a red perianth documented under a homotypic synonym checked against the current POWO taxonomy. A white-form name in the synonym list is not by itself a colour observation.
- A third colour case explicitly describes whitish staminate flowers and green pistillate flowers: both categories have biological context.
- The fourth colour case has yellowish or reddish tubular florets and a whitish involucre in a regional species account; a second botanical database records white and yellow/orange as dominant perianth colours. The frozen yellow/orange occurs in the account, but hold the question of dominance and organ identity. Do not conclude the later white classification was caused by confusion of organs.
- Two form cases document tubular individual florets in flower heads (one without a later key; the other with a later composite_head state). Both observation units can apply simultaneously.
- One form case supports a capitulum and ligulate florets, but the original residual other_described code is not independently diagnosable as a morphology.
- One form case has explicit standard, wing and keel petals supporting papilionaceous architecture. A different organ, the calyx, is described as tubular. This supports the later structural interpretation without demonstrating the origin of the frozen code.

Providers inspected include Flora of China and Flora of North America via eFloras, Kew POWO flora descriptions, WFO treatments, Flora of Pennsylvania, Provincia di Prato and Acta Plantarum. No source prose or focal species identifiers are exported. Current public descriptions do not establish historical source selection or redistribution permission. The eight observations should not be treated as a statistical accuracy estimate or counted as eight newly certified historical cells.

## Scientific consequence and next gated task

The ontology mixes individual floral architecture with display-unit categories. Because the paper uses categorical joint profile rarity and one-axis Hamming distance, changes in one form code can change the reference prevalence of an entire profile and its neighbors. The findings justify a bounded coding-sensitivity diagnostic: assess reference-profile membership and rare/common bin movement under an explicitly counterfactual recoding of the 67 recorded head alternatives, and only then evaluate a matched-island sensitivity if the reference perturbation is material. Do not substitute the later values for the historical labels or treat them as author-adjudicated corrections. A separate sensitivity excluding residual other_described or keeping primary colour and secondary/sex-specific colour distinct may be informative, but is not part of this executed audit. No new biological model, effect estimate, accepted trait label, historical-source certification, release right or submission. The main manuscript and original figures remain unchanged.

## Follow-up: reference-level coding sensitivity executed

[Reference sensitivity](B_HEAD_REFERENCE_SENSITIVITY_20261209.md) now reports an actual counterfactual recode of the 67 head alternatives, on a temporary copy only. Exact original 100-profile set remains unchanged; genus rare bins 37 to 36, species rare 29 to 28. Eighteen species change genus-count bin. Island-level comparison is still untested. This supersedes the pending reference-only step above; no original labels changed.
