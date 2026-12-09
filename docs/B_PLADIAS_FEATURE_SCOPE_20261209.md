# Article B: Pladias feature-specific provenance and current-source pilot — 9 December 2026

## Authenticated scope

The [later-pointer triage](B_TRAIT_LATER_LINEAGE_TRIAGE_20261209.md) identified 1,609 cells with a Pladias-family token among the 3,831 cells without qualifying historical locator candidates. This is a provider-pointer scope, not a count of selected observations or licensed cells. Reproduced locally from the owner-only restored archive (original SHA256 b7d7f357d9d4d93062abc4671f27434725f6e0da07c48c1c574c2b601c64f999), the authenticated historical Git checkout and the pinned producer code; five original member hashes and both later ledger hashes verified. The same 6,702-cell reference and 2,871-cell historic locator tier reproduce. No historical package-gate rerun or biological fit.

The archived [public restart Pladias records](https://github.com/zuizui0223/island/blob/d259c5cdd364ce1e49b1ecdafe726fa37890f2c8/data/v2/staging/traits/restart_pladias_reviewed_20260907.json), Git blob 725fe52fe00523bc226f116c1ed35d5dc6057803, contain 45 cached-contract reviewed records and supply an unambiguous mapping of these four feature tokens to traits. They are not newly reviewed focal cells. All 45 retain source citations; the archived review is not an independent human or biological remeasurement. The fifth token, feature 145 (mating system), is not represented in this floral scope.

| Feature ID | Historical citation-signature suffix | Archived trait identity | Current database source citation |
| --- | --- | --- | --- |
| 319 | 641bb97c4472e29264c10f5d | flower_primary_color | Štěpánková & Grulich (2019), Flower colour |
| 7 | 890e3c1e6c0650cb63d8205c | floral_form | Grulich, Holubová, Štěpánková & Řezníčková (2017), Shape of the sympetalous corolla or syntepalous perianth |
| 9 | 1899667812903838d03fe440 | floral_symmetry | Grulich, Holubová, Štěpánková & Řezníčková (2017), Flower symmetry |
| 323 | ee062f3f6427cb134d901f04 | inflorescence_display | Not an Article B floral form or symmetry feature |

The historical feature-to-trait mapping is from the exact archived public records. Current source citation labels were checked separately on the [official trait descriptions](https://pladias.cz/en/plantkey/), retrieved 9 December. This does not certify identical historical modal text or current citation-signature hashes. The [historical importer](https://github.com/zuizui0223/island/blob/82ea5608a70d9b76ff9619f66dc5cbaaa4f2573b/src/island_v2/pladias_traits.py) maps feature labels to trait-specific categories. Its form normalizer does not recognize the current category 'labiate'; unknown/multistate combinations must not be silently collapsed during new source checks. No existing label has been changed.

## Measured feature-specific result

| Trait | Provider pointer | Corresponding feature | Mixed correct + other features | Other features only |
| --- | ---: | ---: | ---: | ---: |
| Colour | 563 | 563 | 0 | 0 |
| Form | 314 | 302 | 302 | 12 |
| Symmetry | 732 | 723 | 624 | 9 |
| Total | 1,609 | 1,588 | 926 | 21 |

The source scope represents 739 species. The 974 cells with no other provider family have a corresponding Pladias feature. All 21 cells with only unrelated Pladias features have at least one other family pointer, not a verified alternative source.

The representation-specific test localizes the problem. The later **atomic** ledger contains 1,588 cells in this scope, all with a matching feature token, state and quality; none has an unrelated Pladias token. The later **snapshot** contains all 1,609, including 926 mixed-feature and 21 unrelated-feature-only cells. Thus all 947 cells containing unrelated Pladias tokens occur in the snapshot representation in this test. The preserved [restart integration code](https://github.com/zuizui0223/island/blob/d259c5cdd364ce1e49b1ecdafe726fa37890f2c8/scripts/integrate_reviewed_restart.py) distinguishes atomic rows from a combined structural-complexity axis and unions lineages at axis level. This is consistent with cross-trait token inheritance; the exact step producing the inherited snapshot tokens has not been traced. Do not interpret a snapshot lineage as atomic evidence. No inference that the frozen trait values are erroneous, and no global correction of other provider families based on this one test.

## Current public-source pilot

Three exact species pages from the official Pladias portal were inspected using indexed provider pages retrieved on 9 December. Six cells in the focal complement had observable singleton feature values: two colour, one form and three symmetry. All six mapped to the frozen states, and all six have the corresponding historical feature token. A subspecies-only search result was not used to confirm a species-level row. Source observations and the focal join stay owner-local. The pilot is opportunistic, not a representative random sample; it does not certify original selected sources, establish an error rate or independently validate all 1,588 cells. Historical and current source definitions can differ. No permission follows from page accessibility.

## Citation and access decision

The [official Pladias Management and Access Rules](https://pladias.cz/en/download/features), checked 9 December 2026, distinguish research use of public data from provider-controlled access and dissemination; substantial use requires contacting the Governing Board to discuss cooperation. The database attribution includes Chytrý et al. (2021), doi:10.23855/preslia.2021.001, and relevant trait-specific sources. Flower colour includes reported variation and can refer to parts other than corolla; symmetry includes conventions for bisymmetric and spiral flowers; form is restricted to applicable fused floral structures. These matter for biological interpretation. Do not treat a web citation or numerical code as a blanket redistribution license.

The existing Article A [unsent Pladias permission draft](https://github.com/zuizui0223/island/blob/main/research/chapter1_fd_integration_20261125/rights_review/TARGETED_PERMISSION_REQUESTS_UNSENT.md) covers reproductive features. Add B as a distinct scope in a coordinated author-approved approach, not a second unsolicited request. Draft addendum, not sent:

> Our separate Article B examines floral trait combinations (colour, form and symmetry) in island floras. A provenance audit identified 1,588 state- and quality-concordant later atomic cells with relevant Pladias features (319, 7 and 9) within a 1,609-cell provider-pointer scope involving 739 species. These are candidate-source counts rather than a certified historical selection count. We would appreciate confirmation of relevant source versions and attribution, advice on cooperation, and clarification of permissions for aggregate reporting, normalized categorical codes, controlled reviewer access and any public derived-table release. Exact scope and collaborators would be supplied only following author approval and an appropriate access arrangement.

No contact, submission, data sharing or permission has been granted. Next, use feature-specific atomic pointers and validate actual source statements; do not promote the 21 unrelated-feature-only cells as Pladias evidence. Audit the 559 BIOLFLOR-family candidates by original feature/product before source attribution. Preserve the previous 6,483 broad pointer union as a retrieval diagnostic, not a verified trait-specific citation count; no need to repeat full-ledger overlap.

## Executed materials

[Owner-local audit](../analysis/source_audit/audit_b_pladias_feature_scope_20261209.py) SHA256 f21dc5eab0fab46189485098cf0467d3162dcb6dfbd9e4bfe7ba039e671cd6ff; [aggregate receipt](../evidence/B_PLADIAS_FEATURE_SCOPE_AGGREGATE_20261209.json) SHA256 24b207492718edda28dc7bf9c7eb60461f0e4d6509986bd284630d2603649db9 (2,493 bytes). Local synthetic fixtures and actual original-input execution passed. Replay with the authenticated custody scripts on PYTHONPATH, restored archive, historical checkout and optionally the owner-local observation JSON (unique species, trait, source taxon, raw value, provider URL, retrieval_kind and date). The latter contains only the manually checked public source statements, but is withheld because the focal join is private. No new source permission, original selected lineage, trait labels or biological fits.
