# v178 — Same-species test of experimental reproductive assurance and realized genetic selfing

**Outcome: coverage-limited, not a confirmation of the v177 differential interaction.** The 5,424 fixed v177 sister-pair × region × scale rows were retained. The original rank-based assurance and measured multilocus selfing (1 − Tm) indicators share 19 native taxa, 18 genera. Both indicators were calculated from precisely the same contributing native species, excluding the focal genus. Audited exact synonym matches did not expand this intersection. Adding measured seed production per flower (SFL), averaged within the experimental source before combining source ranks, gives 21 species / 20 genera. The across-species descriptive rank–selfing correlations are 0.009 and 0.013, respectively; neither validates nor refutes a contextual interaction.

## Coverage and matched contrast

The v177 full covariate set (with matched coverage and original two coverage counts added) requires ≥3 matched species, ≥2 genera per region, adequate rows, sister pairs and geographic blocks. No original-rank rows pass the species threshold. The expanded set yields 67/71 complete augmented-color rows (250/500 km) from 3 regions and 2 geographic blocks at each scale; none meet the model support gate. **No confirmatory regression is estimable.**

Exploratory ≥2-species contexts use a smaller fixed covariate set; the original/unmatched indicators are calculated on exactly the same pair rows as matched indicators. The table gives differences in the standardized color × indicator coefficients (genetic minus assurance; not the interaction alone), two-way geographic/genus cluster intervals, augmented color endpoint:

| Radius | Rows / regions | Matched, row-weighted (95% CI) | Original, row-weighted (95% CI) | Matched, region-weighted (95% CI) | Original, region-weighted (95% CI) |
|---|---|---|---|---|---|
| 250 km | 96 / 11 | 0.094 [−0.499, 0.687] | 0.152 [−0.241, 0.545] | 0.271 [−0.926, 1.468] | 0.551 [0.177, 0.926] |
| 500 km | 149 / 13 | −0.069 [−0.428, 0.290] | 0.215 [−0.031, 0.462] | −0.133 [−0.951, 0.685] | 0.442 [0.296, 0.588] |

The smaller original matched rank set yields extremely unstable positive coefficients (row-weighted +8.885/+5.973); the two interaction columns correlate 0.998/0.996. These are not biological effect sizes. The expanded matched model is less collinear but remains sparse; signs change with radius and uncertainty includes zero. Equal-region weighting is a sensitivity, not an independent replication. Synonym-expanded and exact expanded models are identical and not independent evidence. The original context on these selected rows retains a positive region-weighted difference, so the loss of support is not necessarily just a change of sampled rows; the paired differences between fitted models are descriptive, not a test of their difference. Neither causality nor direct reproductive isolation is measured by these visitor-guild outcomes.

## Reproduction
Run matched.py, expand.py and fit_matched.py with the indicated private inputs (see CLI/source), in that order. Private species rows are not in the Git repository. The checked-in aggregate moments permit `python analysis/b_own_db_radiation_v178/verify.py` to independently verify all 44 exploratory models and 5,800 numerical fields. This CI is not a fresh rebuild of the direct-measurement records. No data are imputed. Further evidence requires obtaining independent paired direct measurements, not repeatedly resampling a handful of regions.
