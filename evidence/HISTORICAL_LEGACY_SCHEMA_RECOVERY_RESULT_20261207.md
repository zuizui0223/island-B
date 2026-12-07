# Historical legacy-format floral evidence recovery — 7 December 2026

## Verified result

The prior [historical packet audit](HISTORICAL_TRAIT_PACKET_AUDIT_RESULT_20261207.md) recovered 90 exact B state/quality/locator records with modern individual-review metadata, leaving 44 evidence and 57 audit files outside its schema. This diagnostic retains the same 263 authenticated files and the exact original historical checkout `82ea5608a70d9b76ff9619f66dc5cbaaa4f2573b`, not a later v1 substitution. The source-only header census [47758900640](https://github.com/zuizui0223/island/actions/runs/47758900640) succeeded without loading protected inputs. The legacy recovery [47759367983](https://github.com/zuizui0223/island/actions/runs/47759367983) succeeded, job 146429985722, [source commit afb2e67](https://github.com/zuizui0223/island/commit/afb2e67733acfb5a45a9ca4ba89958528c9f3fdd). All five frozen input hashes and historical producer-code identities were checked. The same historical file-manifest SHA256 is `19954a277a4b311106e7a65fd52de839e29b9ae3b62af263a06b84c9ab4d4865`.

| Previously unassessed evidence format | Files | Rows | Treatment |
|---|---:|---:|---|
| Historical common EVIDENCE_COLUMNS | 37 | 208,829 | Map original quality to evidence_quality, retaining exact species_direct, source and state requirements |
| Accepted WFO bulk | 1 | 6,445 | Original converter assigns high/species_direct only on promotion-accepted rows; multicolour follows historical serialization |
| Accepted Flora Online and PROTA page records | 3 | 768 | Separate matching-state/URL/quote leads; no imputed scope, quality or lineage |
| Europe PMC accepted full text | 1 | 8 | Historical converter is reproductive-only, not a floral-morphology source |
| Rebuilt Validated-Low evidence | 2 | 133,249 | No direct original-source locator; not promoted |

The old common schema and legacy individual-review field meanings are documented by the pinned `integrated_trait_coverage.py` and `open_web_common.py`; WFO uses the pinned `integrate_wfo_bulk_round2_20260807.py`. All six relevant historical code file hashes plus the exclusion-ledger hash are in the [aggregate receipt](HISTORICAL_LEGACY_SCHEMA_RECOVERY_AGGREGATE_20261207.json). Recheck all 19 original exact or narrow lineage-prefix exclusions. The 90 previous individual-review matches reproduce and all survive this exclusion list. No frozen biological records are changed. Of 57 previously ineligible audit files, 39 can be interpreted via documented explicit flags or accepted_correct fields; 18 remain unmapped (including selection/summary and other non-equivalent records). Individual legacy review matching requires exact original record ID, species, trait, state, URL and quotation, positive recorded review, reviewer/date and cultivar safeguard; when present, lineage and quality must agree. Negative recorded reviews are not promoted. This tier does not assert the stronger modern candidate/content hash contract or independent human review.

## Unique frozen B cell counts

| Evidence tier | Colour | Form | Symmetry | Total | All three axes |
|---|---:|---:|---:|---:|---:|
| Previous modern review matches | 26 | 26 | 38 | 90 | 9 species |
| Legacy exact state and quality locator after historical explicit exclusions | 741 | 813 | 1,235 | 2,789 | 314 species |
| Additional locator cells beyond old 90 | 736 | 813 | 1,232 | 2,781 | 309 species |
| Union of old and legacy locators | 762 | 839 | 1,270 | 2,871 | 339 species |
| Legacy exact-row review | 38 | 75 | 85 | 198 | 1 species |
| Additional individually reviewed cells beyond old 90 | 35 | 75 | 85 | 195 | 1 species |
| Union of old and legacy row-review tiers | 61 | 101 | 123 | 285 | 10 species |

The 236 WFO converter matches are contained in the 2,789 legacy locator cells, not additional to them. The union of locators is 42.84% of 6,702 frozen values, and the union of review tiers is 4.25%. All-three species in the union are recomputed on the combined cell sets, not obtained by summing stage counts. The locator tier is a discovery inventory, not an accepted-evidence table: it is counted before removal of candidate-specific negative audit keys, although after the explicit historical exclusion ledger. Nine frozen cells have at least one matched candidate with a negative or incomplete recorded review and these candidates are withheld from the individual-review tier; the cell may have another qualifying record. Multiple matching lineage leads occur for 355 legacy cells; 12 have a different-state direct lead as well. No lineage is chosen from these conflicts. The accepted Flora Online/PROTA tables supply another 13 exact-state leads lacking explicit quality/scope/lineage fields; zero match the current review-join tier and they are not added to the 2,871. These are documented limits, not evidence of biological absence or proof of historical selection.

## Disposition

The original promoted evidence artifact remains unavailable. Exact historical selected-observation identity certified: zero; actual B-cell redistribution permission certified: zero. The historical locator leads are distinct from the later v1 concordance evidence and may overlap it; do not add the totals. Old source-package candidates are not automatically original accepted observations, even when their values agree. Next substantive source task is to verify actual historical source-package acceptance manifests and their row-level membership, then check exact surviving lineage candidates and source-specific rights; do not rerun the now-complete schema census or loosen individual review requirements. Keep the 18 non-equivalent audit formats and the 13 incomplete page leads explicit. No ecological fit, status change, data release, or new rights decision. Both PRs remain draft/unmerged.

[Complete aggregate](HISTORICAL_LEGACY_SCHEMA_RECOVERY_AGGREGATE_20261207.json): artifact 16033204321, 2,154 bytes, reported SHA256 `c65ea871c34ad183825d27565c294ab864e0a13fbe2f2e90bca3ef69a884c58b`. Parsed successful stdout and verified artifact metadata; ZIP bytes not independently downloaded.
