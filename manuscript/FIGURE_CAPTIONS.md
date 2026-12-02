# Article B — figure legends and aggregate rendering receipt

Author-review only. The five SVGs are mechanical plots of reported aggregates in the pinned S10–S12.2 evidence and claim plan, not new fits. Intervals are the specific reported conditional block intervals (pointwise for the mismatch panel); hollow markers denote point estimates without a plotted interval. No confidence interval is invented. All plotted contrasts retain their original estimands, not a shared sample definition. Final visual proof and author approval remain open.

## Figure 1. Nominal diversity and profile recurrence
[SVG](../figures/author_review/figure_1.svg). A–C: Northern midlatitude island-minus-source marginal Q, joint Q and open-radial share (743 islands, 53 blocks; candidate source reference), shown under block-equal and first-source-equal weighting. D: median species and profile Jaccard overlaps across 2,000 sampled island pairs, including profile overlap after excluding shared taxa. These descriptive overlaps are not a convergence test. The southern, native and alternative-source limits remain in the text.

## Figure 2. Rare-minus-common coverage and the comparison frame
[SVG](../figures/author_review/figure_2.svg). A: separate regional 15-genera/15-species profile-count-adjusted comparisons with focal-name exclusion; B: separate tropical same-five/eight-genus raw (not profile-count-adjusted) designs; C: literal-native 15-genus profile-count-adjusted scope; D: paired WCVP regional-native-compatible minus broad-scope gap. The comparisons in A–C do not share a common cohort, genus count or (for B versus A/C) endpoint; they cannot quantify attenuation. The 26 southern entries in A refer to the reported 15-genus design, not the original 926-source-comparable nominal-diversity denominator. An interval spanning zero does not establish equivalence; D does not identify an introduced-species effect.

## Figure 3. Rare coverage accounting
[SVG](../figures/author_review/figure_3.svg). Tropical and northern midlatitude species-count-matched rare-only coverage differences partitioned into shared and one-sided recorded genera. Shapley terms add to the total, subject to rounding. The endpoint is rare coverage alone, distinct from Figure 2. The partition does not reconstruct extinction, colonisation or selection.

## Figure 4. Repertoire mismatch, systematic distance and reference dependence
[SVG](../figures/author_review/figure_4.svg). A: tropical-minus-northern balanced mismatch under independent equal-k draws, with pointwise intervals; neither primary coherent genus-grade Holm test passed. B: symmetry–depth systematic contrast, genus-grade expectation and post-result residual (Holm 0.028 over two endpoints; grade, source and native limits retained). C: arithmetic mean-direction and heterogeneity components without separate reported intervals. D: same-island, common-size first-ranked-minus-pooled candidate-source gamma difference in percentage points. Panels represent different statistics and must not be pooled.

## Figure 5. Conditional prediction and carrier completeness
[SVG](../figures/author_review/figure_5.svg). A: coverage-adjusted isolation slopes for northern excess MI and tropical marginal Q; neither residual passes the coherent genus-null focal Holm criterion. B–C: observed and predicted slopes and MSE reductions from the earlier held-out species prediction conditional on known genera, under two seeds; not independent replicates or predictions of assembly. Tropical forecast draw ranges include zero. D: ordered accounting of the change in the tropical radial-minus-bilateral deep contrast under four-axis carrier restriction. No four-axis primary residual test passed. The arithmetic components are not independent effects.

## Reproduction and verification

- Input: `figures/author_review/aggregate_inputs.json` (source revision `52ba23c549904631bfb8607f7461f1d0ecf20423`).
- Renderer: `node scripts/render_aggregate_figures.mjs`; exact-file comparison: `node scripts/render_aggregate_figures.mjs --check`.
- At committed revision `451cb5fb5f21642cbd8b2df8efddc9bd24c1a782`, the five SVGs were fetched back and checked against their input data: 50 displayed point values, 25 interval-marker counts and interval endpoints, 72 tick values. All passed. Partition arithmetic and value/interval/tick bounds were checked before generation. Axis rounding was corrected before read-back. This is not a local Node rerun, independent source audit, visual proof, or original protected-input replay.
- Input blob `571a2797166ec8d9f2365d0ba21421049558f6dc`; renderer blob `a54a1ad0a8cbc02b054122a1cb80af2d5e084dd6`.
- Figure 1–5 blobs in order: `a1c80ef38b2d5b27f1d40af6246a9aab73f4c30f`, `b176974360984c2bf4da032823cb7f9816a34fc4`, `141e4c3983b171525dc4c2de517be26c1d406735`, `3be0eb50bc1ef79567322375148cee99096cf6b4`, `01bc82b21bc36af9d6953264513a27eafa6403a5`.

## JBI working-format check (2 December 2026)

Official author guidance: https://onlinelibrary.wiley.com/page/journal/13652699/homepage/forauthors.html

Research Article candidate: structured abstract up to 300 words, main text normally up to 6,000 words and approximately six display items; short running title and anonymous manuscript with separate title page. The structured abstract and figure links are prepared for review. Five figures fit the usual display-item allowance, not a guarantee of eligibility. Final title page, scientific and prose review, comprehensive reference/novelty check, rights, data/code access at submission and permanent archive are unresolved. Legal sharing restrictions must be described and editorial exceptions are not assumed. No fabricated authorship, declarations, reviewer-access URL or DOI. No submission.

The companion A publication boundary is recorded in island #377 and `docs/PUBLICATION_BOUNDARY_20261202.md`. This figure release transfers no protected raw rows, cohort keys, credentials, third-party licensed material or historical aggregate CSVs. It reproduces only already published-in-repository reported summary values. The original figure values remain historical. Same-k replay and post-result exact/nested diagnostics have since completed; see [same-k result](../evidence/SAME_K_GENUS_IDENTITY_20261202.md) and [exact/nested result](../evidence/EXACT_NESTED_FRAME_20261202.md). The later [alternative-donor diagnostics](../evidence/ALTERNATIVE_DONOR_RESULT_20261202.md) also completed. These newer results are not plotted in the five existing figures.
