# Article B v238 — Nature Ecology & Evolution initial Article candidate
2 January 2027. Based on v235, integrating v184, v190, v202, v236 and v237 and reviewing the v149–237 research record.

**Geography and shared interactions shape island plant diversity**

Geographic subdivision and ecological opportunity organize different dimensions of diversity. Biotic interactions have two roles: partner diversity expands individual plants' ecological opportunities and also permits partitioning among plants; functionally similar partners can supply potential alternatives. Reproductive assurance modifies which ecological axes differentiate. The primary evidence is matched observational comparison, supported by dated-tree contrast proxies, source-specific interaction comparisons and experimentally referenced fertility/effectiveness evidence. This is a standalone B manuscript, not a revision of Article A v09.

## Author-review materials

- [Article text (Markdown)](manuscript.md), [Word](documents/B_v238_Manuscript.docx), [PDF](documents/B_v238_Manuscript.pdf)
- [Five main figures (PDF)](documents/B_v238_Figures.pdf); individual vector PDF, SVG and PNG files in [figures](figures)
- [Supporting Information (Markdown)](SI.md), [Word](documents/B_v238_Supporting_Information.docx), [PDF](documents/B_v238_Supporting_Information.pdf)
- [Cover letter (Markdown)](cover_letter.md), [Word](documents/B_v238_Cover_Letter.docx), [PDF](documents/B_v238_Cover_Letter.pdf)
- [Japanese synthesis and evidence audit](audit/v238_evidence_audit_JA.md); [all 89 integer-version allocations](audit/version_coverage_v149_v237.csv)
- [Archived checkpoint summaries](audit/source_readmes.zip), [SHA-256 source index](audit/v238_source_index.csv), [recovered v171/v172 corrected comparisons](audit/v171_v172_corrected_tests.csv); v236/v237 anonymous aggregate replay receipts are in [audit](audit).

## Reproduce and verify

From this directory, run:
```bash
python source/verify_package.py
python source/draw_figures.py
python source/build_documents.py
```
The first command uses Python's standard library and verifies the published evidence index, figure data, document package and checksums. The second requires matplotlib; the third python-docx and Pillow. DOCX outputs were rendered with LibreOffice and visually checked. The five-figure PDF combines the individual vector panels in order. The package verifies aggregate outputs and source consistency, not independent refitting of every model or private biological input. The archived Markdown checkpoint summaries are available inside the ZIP at the recorded audit-relative paths.

The 425-island core and 440-island extended native lists are distinct source inventories; not all islands have measured networks or reproductive experiments. Oceanic-only and all-origin model supports are labelled explicitly. Observations, structural alternatives and per-visit effectiveness are distinct. Original owner-restricted species/site rows and credentials are not included. Submission requires final author/affiliation/contribution, funding, competing-interest, source/citation and data-availability confirmation; all-author approval and actual submission have not occurred. Earlier manuscript files and analyses remain historical records.
