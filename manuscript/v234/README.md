# Article B v234 — integrated author-review manuscript

2 January 2027. Standalone author-review version. No submission, author approval or new biological fit.

**Terrain and the dual role of biotic interactions in island plant differentiation**

## Files

- [Manuscript](manuscript.md) — [Word](documents/B_v234_Manuscript.docx) and [PDF](documents/B_v234_Manuscript.pdf)
- [Supporting Information](SI.md) — [Word](documents/B_v234_Supporting_Information.docx) and [PDF](documents/B_v234_Supporting_Information.pdf)
- [Combined vector figures](documents/B_v234_Figures.pdf) (five main figures + Fig. S1); individual editable SVG, PDF and high-resolution PNG in [figures/](figures/)
- [Figure-data CSV](figure_data.csv) plus [plotting and Word-building scripts](source/)
- [v233 evidence ledger](audit/v233_evidence_audit_JA.md) and [source index](audit/source_index.csv). The SI incorporates the 43 prior tracked entries (G1–G11, P1–P9, N1–N8, A1–A12, O1–O3) plus D1–D9 restored from earlier checkpoints; these are tracked result entries, not independent discoveries.

## Scope

The main contribution is the matched comparison of geographic and ecological response dimensions, and the dual role of interaction architecture as structural backup and a source of ecological differentiation. The observed associations do not establish causal pollen flow or a speciation rate. The v231 direct-endemic AF × mobility × terrain test remains unsupported. The audit captures the located version-level results, not every historical model or unlocated commit. Earlier repertoire, Fabaceae and woodiness studies are retained as separate editorial history in SI S6.

Only the draft documents, aggregate figure data, figure/build scripts, evidence ledger and source index are mirrored here. The full owner-side review package retains the original source snapshots and selected legacy job-log extracts; those are intentionally not duplicated in the public repository. No private raw species/island joins, unpublished exact locality rows, or credentials are included. Author list/order/affiliations, source/raster/tree release manifests and permission/data availability still require owner confirmation. 

## Reproduction

From this directory, use Python 3 with matplotlib, numpy, python-docx and Pillow:

```sh
python source/draw_figures.py
python source/build_documents.py
```

The CSV captures the recorded plotted estimates and descriptive values (some descriptive bars use the same recorded values in the plotting source). The scripts render the figures and produce DOCX files; they do not refit the original biological models. PDFs are supplied as rendered proof files.
