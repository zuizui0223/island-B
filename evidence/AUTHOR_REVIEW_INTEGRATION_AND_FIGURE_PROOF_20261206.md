# Article B manuscript integration and figure proof — 6 December 2026

## Outcome

The author-review main text, supporting information, source register and four main figures now represent the completed supporting diagnostics consistently. This is an editorial and graphical revision based on the frozen public aggregate reports at parent commit `b88d51da21d47b72a275cd2a1cef7fb5a33a1a48`; no biological fit or source-data acquisition was rerun.

## Scientific interpretation and supplement structure

- **Trait uncertainty:** the exact disputed-native membership envelope conditions on recorded trait states. The later trait-concordance restriction addresses another uncertainty: broad rare-neighborhood deficits persist, whereas the n15 regional native contrast attenuates and its block-weighted intervals include zero. Neither check substitutes for the other.
- **Visitor calibration:** Note S12 documents the pairwise and plant-level EuPPollNet checks already in the main Results. Eight of 48 pairwise sensitivity panels are estimable and their intervals include zero; 12 graded-rarity panels of 64 total plant-level panels are estimable and all 24 endpoint intervals include zero. The rare-specific and within-genus panels fail support. Nonestimable panels are not null effects, and the two analyses share data.
- **DoPI feasibility:** the original-method bound is at most 29 potentially eligible groups from the fixed 37, below 30. The observed 23-group DO/all-all metadata frame is a different screen. No DoPI effect or exact retained-group count is reported. The complete [original-source decision](DOPI_ORIGINAL_SOURCE_REVIEW_RESULT_20261206.md) and [anonymous receipt](DOPI_ORIGINAL_SOURCE_REVIEW_AGGREGATE_20261206.json) remain unchanged.
- **Numbering:** the supplement has 13 consecutive notes. New S12 covers concordance and visitor-based calibration. Existing reproductive/floral carrier text was moved unchanged to S13. The original 20 empirical table blocks, 157 body rows and the separate figure index are unchanged.

The main Discussion and conclusion now distinguish the unresolved functional calibration from a demonstrated absence of ecological function. The primary five-genus family remains failed; actual native-resolution support remains 15/8/9. No supporting check is promoted to an independent validation or a new FD result.

## Source-status correction

The source register's pending precursor check was replaced with its actual completed outcome. [Run 47615948736](https://github.com/zuizui0223/island/actions/runs/47615948736) succeeded computationally, but its candidate is byte-identical to the later v1 ledger and does not reconstruct the original compact table. This is not recovery of original trait observations. Counts come from successful job logs; no independent ZIP validation is added here. See [discrepancy result](ATOMIC_DISCREPANCY_ACCOUNTING_RESULT_20261206.md).

Conversely, historical mainland donor identities and the declared GIFT 3.2 version are recovered for 321 lists and 74 reference IDs, with same-version bibliography linkage complete. Historical citation-text identity, original atomic evidence, island-origin provenance, GBIF attribution and permissions remain unresolved. See [bibliography result](DONOR_BIBLIOGRAPHY_RECOVERY_RESULT_20261206.md) and [current source register](../docs/B_DATA_ACCESSIBILITY_GATE_20261205.md).

## Figure defect, correction and verification

The original four SVGs were first reproduced byte-for-byte using the repository renderer and then rendered with Inkscape. All labels were inside the canvas, but Figure 4's rightmost text had only 1.54 SVG units of margin. At a 180 mm placement width, original 13-unit tick text would be only 4.88 pt in Figures 1–3 and 4.61 pt in Figure 4.

The revised figures are **180 × 272 mm**, with a 900 × 1360 viewBox and four vertically arranged panels. Minimum figure text is **7.37 pt**, body text **8.50 pt**; value anchors have 32 SVG units of right margin. All estimates, uncertainty intervals, exact ranges, axis domains, labels and source references are preserved. The only approved wording change removes “Both” from Figure 3C's source-equal note.

The revised renderer passed its 48 point/interval-triple and 16 deterministic-range checks. All four PNG renders were inspected; a bounding-box check covered 315 text elements with zero outside-canvas objects. The distinct failed-primary, post-result and deterministic-envelope labels remain readable. A five-page vector PDF was then produced: four A4 pages place the figures at exactly 180 mm width, and the fifth contains all four legends. All five final PDF pages were rendered and visually inspected. Text remains within the pages and the minimum extracted font size is 7.37 pt on figure pages.

Reproduction:

```bash
node scripts/render_focused_review_figures.mjs --check
python scripts/build_focused_figure_proof.py --output output/pdf/Article_B_Figure_Proof_180mm_20261206.pdf
```

The PDF builder requires Inkscape, ReportLab, pypdf and Liberation Sans. [Machine-readable proof receipt](AUTHOR_REVIEW_INTEGRATION_AND_FIGURE_PROOF_20261206.json) records input preservation, exact output digests, physical dimensions and the scope of these checks. The repository's aggregate preflight additionally verifies the frozen 20-table mapping, local review-document links and deterministic SVG generation on branch updates.

## Limits and disposition

This completes the specified assistant editorial and 180 mm visual proof. Actual author review, final journal-specific placement, original evidence and source-specific permissions remain open. The figures do not constitute biological re-estimation, new native determinations, rights clearance or submission approval. Keep island #379 and island-B #1 draft/unmerged; retain the failed primary, insufficient actual native support and closed fixed-cohort DoPI screen.
