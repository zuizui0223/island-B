# Figure captions — B v37 (author review)

## Figure 1. Rare-profile coverage at equal genus richness
Use the unchanged [original Figure 1](../figures/focused_review/figure_1.svg) and its complete caption in [original captions](FIGURE_CAPTIONS_JOINT_REPERTOIRE_20261207.md). Panels distinguish absolute rare coverage and profile-count-adjusted rare-minus-common coverage, for exact and inclusive radius-one hits, 15 genera, northern midlatitude (742 islands) and tropical (106). Island minus donor; block-equal conditional 95% intervals.

## Figure 2. Taxonomic sampling frame
Use unchanged [original Figure 2](../figures/focused_review/figure_2.svg) and its original detailed caption. Prespecified matched-five-genus test fails in both regions; eight-genus and alternative donor comparisons are post-result sensitivities. Do not claim a successful genus-matching test.

## Figure 3. Regional neighbourhood gaps compared with random thinning
[Vector figure](../figures/repertoire_v37/figure_3_v37.svg). Panel A compares the rare-minus-common percentage-point difference in empty exact-one-mismatch neighbourhoods among shared island–mainland species with the analytical random subset expectation for the same number of shared species. Panel B shows the observed minus expected contrast under progressively different null constraints: uniform species count, counts by mainland regional occurrence frequency, or counts by genus. Only mainland-supported profiles enter; exact matches are not counted as neighbourhood support. Island-equal means, 742 northern midlatitude and 106 tropical island floras; intervals are approximate 95% based on the larger of the two cluster SEs and smaller degrees of freedom. This is a descriptive thinning benchmark, not a test of historical loss.

## Figure 4. Recorded completion of neighbourhoods by island species absent from candidate mainland pools
[Vector figure](../figures/repertoire_v37/figure_4_v37.svg). A: shared-species and all-recorded rare-minus-common empty-neighbourhood differences and their paired reduction, on the same 848 island floras and weighting as Figure 3. B: absolute rare-only completion in 106 tropical floras, not the rare-minus-common endpoint in A. The top bar allocates all completion among documented introduced, documented native, unresolved with strict geographical GloNAF match and remaining unresolved records; the lower bar shows lost completion after deleting documented introduced records, and the additional loss when strict GloNAF-matched unresolved candidates are also deleted. The latter is a fixed-roster counterfactual, not the same estimand as allocation. Stacked portions are accounting categories, not inferred causal shares. No intervals for B; descriptive totals. Absence from candidate donor lists does not establish introduction.

## Figure 5. Joint-profile information at matched margins
Use unchanged [original Figure 5](../figures/joint_repertoire_review/figure_5.svg) and exact original caption. Same observed genus counts, predicted margins and unseen-genus fallback. Scores on the figure use matched common-OR comparison, not the headline 13/19 count from initial independence comparison. Association-slope prediction is separate.

## Supplementary Figures S16 and S17 (v37 labels only)
- S16: [original Figure 3](../figures/focused_review/figure_3.svg), documented-native genus frame and opportunity null, complete frozen caption.
- S17: [original Figure 4](../figures/focused_review/figure_4.svg), exact native-membership/cohort sensitivity, deterministic bounds not intervals, complete frozen caption.

All original figures, captions, numbers and old SI references remain unchanged in the frozen package. The v37 figure labels are editorial mapping only. Figures 3–4 are deterministic visualizations of the regional aggregate tables from v9 and v13; rerender with `python figures/repertoire_v37/render.py` (matplotlib, numpy). No private biological input is needed for this rendering. Figure sources are linked in the [supplementary addendum](SUPPLEMENT_B_V37.md).
