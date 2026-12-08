# GloBI-indexed original-source alternative — completed 6 December 2026

## Bulk-source blocker

The fixed GloBI v0.9 full SUPPORTS archive run [47631209898](https://github.com/zuizui0223/island/actions/runs/47631209898), job 146023943161, failed at the Zenodo download with two HTTP 504 responses. Both frozen project archives and synthetic matching fixtures passed, but no GloBI bytes or global rare-species counts were obtained. The previous retained source-breadth artifact 10328696801 contains a genus-breadth predictor, not the species-by-visitor observation table required here. A bounded Drive filename search found no matching bulk archive. The official [GloBI data access documentation](https://www.globalbioticinteractions.org/data) recommends stable versioned data or original underlying sources; the changing live snapshot is not a substitute for the historical SHA256 pin.

## Verified direct-source acquisition

[Successful source run 47632386796](https://github.com/zuizui0223/island/actions/runs/47632386796), job 146027666406, [source commit fe5f0ed](https://github.com/zuizui0223/island/commit/fe5f0ed566d6836512432f6ea8606e6aff507a5d). Both protected archives, the two public source checkouts, exact file identities and synthetic direction/rank/qualifier tests passed. [Complete anonymous aggregate](GLOBI_ORIGINAL_SOURCE_ALTERNATIVE_AGGREGATE_20261206.json). Artifact 15980357557, 2,327-byte ZIP, GitHub-reported SHA256 `4cd8206c2773bb4bfecc549134014cd6059bf44ab9a071f92e3804b7dca81f5b`; aggregate parsed from successful job stdout, not independently downloaded artifact bytes.

Two fixed original GloBI-indexed sources, selected before outcome inspection for public direct availability and explicit visitation documentation:

- Muschett & Fontúrbel, Chile catalogue (Scientific Data, DOI [10.1038/s41597-022-01195-8](https://doi.org/10.1038/s41597-022-01195-8)); [publisher data](https://github.com/fonturbel-lab/pollination_catalogue/tree/8e987dcd5b67199fc54d46ca468f894ea38e04c9), CC BY-SA 4.0. CSV blob `67a22fdaea281103576e4d97820545b3f599f416`, SHA256 `5159dfde38d110b553e916e5c5022003c8d4031ab144e38922d56f926d46bbdc`. Only explicit, direction-compatible pollinated-by and flower-visited-by labels/IRIs; no generic interaction, seed dispersal, herbivory or nectar robbery admitted.
- Carvalheiro et al. 2008 (JAE, DOI [10.1111/j.1365-2664.2008.01518.x](https://doi.org/10.1111/j.1365-2664.2008.01518.x)), [WorldFAIR REBIPP source](https://github.com/globalbioticinteractions/carvalheiro2023/tree/b71267f81c2e4b3c015a9cc0fafcc884fea1b177), Avon Gorge, UK, 2005/06 field study. Original published TSV SHA256 `4d20e242ebfa3a09cafeb3f9a523b6d669b82d8a8ff9f5df63f53ea3fb220a6a`. Six-row original template header, exact role/term fields. No selected source rows republished.

| Intake | Chile | Carvalheiro |
|---|---:|---:|
| Source rows | 2,619 | 685 |
| Explicit flower-relation rows | 2,606 | 685 |
| Strict species-pair, citation-backed rows | 1,198 | 458 |
| Unique documented record tuples | 1,174 | 349 |
| Original B trait-covered species with cited links | 21 | 10 |
| Original B profiles with cited links | 14 | 6 |
| Cited keys for B trait carriers | 16 | 1 |
| B plants with valid coordinate | 11 | 0 |
| B plants with valid coordinate and event year | 1 | 0 |
| B species-rare carriers | 0/40 | 1/40 |
| B genus-rare carriers | 0/69 | 1/69 |
| Concordant species-rare carriers | 0/37 | 0/37 |
| Concordant genus-rare carriers | 0/60 | 0/60 |

The Carvalheiro source contains one original B rare carrier under either rarity definition and two recorded plant–visitor links for that carrier. Its single reference-only candidate group includes a same-recorded-degree rare/nonrare contrast (two plants, one rare), but no explicit coordinate/year field on the admitted rows and no independent set of local webs. The Chile catalogue has two five-by-five reference-coordinate candidate groups, neither with a rare B carrier, and no five-by-five reference-coordinate-year group. All 24 candidate-support panels across the two sources fail the original numerical gate. **No biological effect estimated.** The additional sources do not establish that floral rarity predicts visitor-niche uniqueness.

## Next boundary

These are two original sources accessed through the GloBI source registry, not a recovered global GloBI release. Their records may overlap earlier compilations; source counts cannot be added as independent observations. The frozen rare-carrier denominators (40 species in 29 species-rare profiles; 69 species in 37 genus-rare profiles; concordant 37/60) provide an explicit target for future source review. The 2026 DoPI v2 publication describes 679,000 records and 3,838 plant species, and retains sampling/effectiveness metadata ([DOI](https://doi.org/10.5281/zenodo.22876365)); actual data not yet retrieved. Do not infer B coverage from its published totals. A larger source-specific acquisition or owner-held exact bulk archive is needed before additional rare-specific estimates. Original B geometry, failed primary, native-status and rights gates remain unchanged. No new protected names exported, no new trait/origin labels or complete web certification.
