# Article B — historical Wang Data S2 row audit and focused discrepancy review (9 December 2026)

## Inputs and actual execution

The exact original private archive and five frozen input hashes were checked. The 2,871 qualifying historical locator cells were reconstructed solely to define the complementary cohort; there was no repeat of the package-membership audit or historical workflow API queries. The frozen universe remains 6,702 cells, 2,234 symmetry values, including 964 without a qualifying historical locator.

The original-era Wang checkpoint at commit `82ea5608a70d9b76ff9619f66dc5cbaaa4f2573b` retains the [checkpoint manifest and source-derived tables](https://github.com/zuizui0223/island/tree/82ea5608a70d9b76ff9619f66dc5cbaaa4f2573b/data/v2/staging/traits/open_web_pilot/wang_2023_symmetry_checkpoint_20260811). Manifest and Git blobs authenticated. All three archived output SHA256s match the original manifest. The raw article supplementary file is reported as `sciadv.adg2555_data_s1_and_s2.zip/adg2555_Data_S2.rdata`, SHA256 `c381206d3f99825fc766e66425a123cea055682432e448358727ecf831d5c45b`. This raw Rdata was **not newly downloaded or independently byte-read**. It is not silently equated with the June 2023 Dryad/Zenodo mirror file used in a separate external analysis.

Actual row checks: all 279,877 archived extraction rows have unique source-row identities and exact historical state conversions. All 28,083 selected evidence rows match the selected extraction rows, reconstructed original record IDs and source excerpts; all 1,636 archived cross-check rows match the corresponding evidence and the recorded old baseline comparison (1,601 positive). The historical family gates and explicit exclusion policy are retained, not re-estimated on B. The producer describes the compilation as Medium, with no upstream row-level source mapping, and avoids treating overlap with pre-existing direct lineages as independent evidence.

## Results

| Scope | Cells | Unique exact species | Same state | Different state | Absent | Same state and historical gate | Same state, gate and quality |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| All frozen symmetry | 2234 | 2018 | 1937 | 81 | 216 | 1272 | 1040 |
| Historical locator present | 1270 | 1245 | 1220 | 25 | 25 | 1073 | 1040 |
| No qualifying historical locator | 964 | 773 | 717 | 56 | 191 | 199 | 0 |
| Later atomic exact-state Wang pointer | 982 | 982 | 982 | 0 | 0 | 982 | 982 |

All 982 literal later atomic Wang-token matches are already within the historical locator set. They have the exact state, Medium quality and the same dataset token in the archived selected evidence. This authenticates the archived compilation row, not the original selected observation. They add no new qualifying locator cells.

In the complement, 199 matching species passed the recorded historical selection gate and all 199 have positive archived cross-checks against the old baseline. Their frozen quality is High whereas the Wang evidence is Medium. They offer supplementary state corroboration/row-level retrieval leads, not new exact-state-and-quality locator certifications. The other 518 concordant rows fail the old selection gate (296 controversial-family, 194 below-family-precision, 22 insufficient-family-audit, six family conflicts). Keep them separate. Of 56 disagreements, 53 were outside the historic gate; three passed it. No matching row in the complement has a nonempty Note2; upstream source citations remain unresolved. No duplicate exact species rows were observed in the B join.

## Focused current-source check of three gate-selected discrepancies in the complement

All three were inspected individually using public species treatments, nomenclatural sources and, where available, published developmental morphology. The owner-local record includes actual source URLs, taxon-identity checks, source-specific observations and disposition; no focal species keys, source rows, or linkable URLs for those focal records are copied to B. Private observation receipt SHA256: `3bf076efbf775188167ad7f04079f2c6345411544fffe6541ad5ba9655902f2b`. Two cases exhibit opposing published categorical descriptions (in one, detailed mature-corolla developmental evidence versus a broader flower-symmetry category); the third has a currently available public species-page description supporting the Wang alternative. These are targeted discordance cases, not a representative accuracy sample or proof of a historical error. All three are on hold pending trait-definition harmonization and author-approved source adjudication; no value is changed.

The source publication [Wang et al. 2023](https://doi.org/10.1126/sciadv.adg2555) describes a two-category compilation and specifically discusses contested family definitions. The [published dataset DOI](https://doi.org/10.5061/dryad.ghx3ffbrh) identifies the compilation, not each underlying floral observation. No original-source rights are inferred from the article or the repository's public availability. The raw FloraWeb release identified in the previous BIOLFLOR audit still could not be retrieved through the web/file-download route; no further claims about those 80 raw records.

## Reproducibility and decision

[Executed code](../analysis/source_audit/audit_b_wang_archived_source_rows_20261209.py), SHA256 `f84267ecf09689c67b8c49cf83f3d1c728f4586913a5438138017e7f290e6c65`, [aggregate result](../evidence/B_WANG_ARCHIVED_SOURCE_ROWS_AGGREGATE_20261209.json), SHA256 `78fcfcb39fc7f8cfdd0880eff15424353463fddf2357bdefad6136a603bf7230`, verified local execution on authenticated private inputs. The 964-row private queue and three case notes are not exported. Replay with the authenticated custody scripts on PYTHONPATH, restored original archive and exact historical Git checkout. Original selected-source identity, rights, trait quality and disagreement adjudication remain separate. No new original selected-lineage certifications, rights certifications, trait labels, biological fits, submission or permissions. Historical exact-locator count remains 2,871/6,702. Close the Wang archived extraction reconciliation; continue with actual statements/metadata from the remaining providers, not another comparison of these identical Wang bytes.
