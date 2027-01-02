# Article B v235 — integrated author-review manuscript
2027-01-02. v234 is the narrative base; v233's direct matched contrasts are restored. Five main figures and Fig. S1. No new biological model fits.

## Main findings and files
- [Manuscript](manuscript.md), [Supporting Information](SI.md): geographic and ecological differentiation, dual roles of biotic interactions, functional scale and reproductive assurance. English author-review sources.
- [Figure data](figure_data.csv) and [plotting code](source/draw_figures.py): figures 1–5 and S1 (CSV figure 6 denotes S1). Values are archived estimates, not newly fitted parameters. Restored rows retain exact v233 verified coefficients and intervals; other v234 rows retain published draft precision.
- Figure 1 restores the v211 external and nearest-island gap comparisons on the same oceanic sample. Figure 2 restores v216 within- and between-island direct matched geographic–guild contrasts; v222 dated support and v228 opportunity-adjusted comparison are in text/SI. Figure 4 restores the v230 direct guild-minus-trait contrast and complementary genus intervals.
- Preserves v234's v185 structural-insurance duality, v195 narrow morphology, v207 endemic/native composition, v224 and v226 replacement/backup, v228.1 brood pollination, v225 flower/visitor overlap, and v205/v227 autonomous fertility results.
- In the standalone author-review package, documents/ contains Word/PDF and the vector figure collection; audit/ retains v234's historical source index and summaries, not restricted raw owner data. GitHub contains the editable text, figures and reconstruction code; historic audit files are unchanged. 
- The strict oceanic panel anchors the landscape result; direct interaction pair and measured-trait panels include other island origins as labeled. Within- and between-island status definitions differ. These are observed contemporary associations, not a direct speciation-rate/pollen-flow experiment.
- No change to Article A v09 or the island repository. B main is not merged. No journal submission. Author/order/affiliations, final original-data reference metadata and raster/tree release manifest, raw-fit reproduction and data availability still require author review.

## Reproduction
Python 3, numpy, matplotlib, python-docx, Pillow. Run `python source/draw_figures.py`, then `python source/build_documents.py`. The latter creates Word documents from editable sources and rendered PNGs. PDF exports are generated from Word and the vector figures. No restricted raw joins are needed to reproduce figures. See v233 evidence ledger and original checkpoint summaries for regression provenance; v209 was not independently available.
