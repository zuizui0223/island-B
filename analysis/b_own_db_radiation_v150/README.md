# B v150 — Which island conditions independently predict species accumulation, climate differentiation and reproductive functional differentiation?

## Scope and result
Read-only successor of island-B v149 (`c84fdc00d7970835c8f19938ae86b59d5a4c5b7d`); all 103 recovered original GBIF archives, the exact own documented native/endemic ledger, trait evidence, and v146.1 raster geography remain the inputs. v149 migrated verification run 52537974793 succeeded. No new raw rows or keys are released. A manuscript and canonical data custody unchanged.

Twenty-two predeclared matched-species panels compare endemic count (log1p), observed climate centroid disparity (absolute), sampled-availability-adjusted climate disparity (excess), and measured/reported reproductive trait-category disparity (not directly observed interaction niche). All responses and predictors use common complete rows and within-genus standardized regressions. Baseline controls: global climate PCs, latitude, plant coverage, coordinate effort, background guild coverage and log nonfocal native flora size. Six driver blocks: area; mainland shore distance; inter-island nearest centroid and other-island area exponentially weighted by great-circle centroid distance (100km decay, 250km truncation); actual internal elevation relief and same-elevation-band fragmentation; raster climate heterogeneity; biotic **proxies** (Bombus climatic suitability and nonfocal native-plant guild entropy). No presence or gene flow is inferred from geometry or suitability. Each block is removed from the full model on identical rows. Delta R² is the loss of within-genus explained variance; not variance causally attributable, and sums need not equal full R². Five outcome-blind balanced spatial-block folds (whole 10-degree blocks) and six longitude sectors held out separately; train-only scaling/intercepts, test genera must have >=2 training rows, island-equal MSE per fold. Positive gain means lower out-of-sample error with that block; small or unsupported folds are retained as such. Not all held islands are independent archipelagos. Direct paired standardized response contrasts use two-way genus/geographic-block uncertainty; Holm across 459 planned primary contrasts (including 54 unsupported slots). Three prespecified interactions tested separately across 27 contrasts. These are cross-sectional exploratory results, not evidence of diversification rates or adaptation.

## New empirical results (owner-local exact inputs, 22 panels)

| Primary panel | Island-genus rows | Islands | Documented endemic species-island rows |
|---|---:|---:|---:|
| Coordinate/status | 1858 | 109 | 622 |
| Pollination guild | 931 | 78 | 69 |
| Colour | 730 | 71 | 117 |

The strongest recurring separation is available climate versus reproductive function. In the reported pollination matched panel, climatic heterogeneity has standardized coefficients +0.387 (endemic count), +0.546 (absolute climate disparity), −0.176 (excess climate disparity), −0.026 (guild disparity). The direct absolute-climate minus guild slope difference is +0.572 (whole planned family Holm p=1.39e-5). Raw minus excess +0.722 and endemic minus excess +0.563 (Holm p=0.0297 for the latter). Strict evidence, >=5 cells, two congeners, <=1000m, alternative fragmentation and native-grid checks retain the strong absolute-climate versus guild contrast. Conditioning on matched richness via endemic fraction preserves it. Remote-only guild comparison is insufficiently supported; remote status/coordinate comparison fits 453 rows. This does not prove geological-oceanic-island adaptation.

Unique within-genus Delta R² on the identical 931 pollination rows:
| Block | Endemic count | Absolute climate | Excess climate | Guild |
|---|---:|---:|---:|---:|
| Area | .0003 | .0001 | .0019 | .0002 |
| Mainland isolation | .0021 | .0042 | .0040 | .0000 |
| Inter-island isolation | .0038 | .0012 | .0037 | .0009 |
| Terrain relief/fragment | .0040 | .0000 | .0028 | .0061 |
| Climate heterogeneity | .0478 | .0918 | .0090 | .0004 |
| Biotic proxies | .0005 | .0113 | .0079 | .0251 |

All five spatial-block folds are evaluable (721/931 rows from genera known in training); dropping heterogeneity increases standardized island-equal MSE by +0.092 (endemic, 4/5 folds), +0.584 (absolute climate, 5/5), +0.048 (excess, 3/5), −0.010 (guild, 1/5). Biotic proxy block has within-sample guild contribution .025 but spatial held-block gain −.008; nonfocal guild entropy slope +.286 (nominal p=.00184) reverses under strict evidence (−.206, p=.129). Thus an animal-interaction mechanism is not identified. Mainland isolation count-vs-absolute slope contrast in coordinate/status panel is +.219 (nominal p=.00265, across-family Holm 1); broad evidence no longer establishes it at corrected threshold. Fragmentation coefficient changes sign across 250m-vs-500m band definitions; no robust independent positive endemic-count effect. Guild entropy × heterogeneity contrasts differ between endemic count and other outcomes in the reported guild panel; not independently replicated and no direct interaction data yet. Only two longitude holdouts are evaluable for the guild model, so no global extrapolation claimed.

## Reproducibility and independent biological-source extension

- `compare_drivers.py`: protected owner-local fit, raw inputs hash-pinned; exports anonymous results only.
- `results/driver_results.json.gz`: 22 panels, all fits/unsupported results, direct response contrasts, block omissions and holdout summaries. Whole global cross-product matrices released only for the 1858-row coordinate and 931-row guild primary panels; no row-, cluster-, taxon- or island-level data.
- `verify.py`: GitHub Actions actually refits full and drop-block OLS from the two anonymous global matrices, checks all slope/contrast identities; cluster uncertainty and geographic holdout summaries themselves are local tests, not rerun on private rows in CI.
- `public_biotic_sources.py`: separate GitHub Actions jobs acquire Marshall native bee checklist archive (pinned DOI/hash, CC BY 4.0), GloPL direct supplementation experiments (pinned source hash), and Web of Life declared pollination networks (strict georeference and positive explicit plant-role edges). Outputs only encrypted source-derived summaries plus aggregate receipts; public-key encryption uses the existing owner recipient. No own flora inputs read. Source data may be unavailable; receipts distinguish retrieval from evidence. The sources have separate estimands and are not presumed independent studies.
- `match_external_geography.py`: owner-local exact GSHHG point-in-polygon (unique interior only) and mutual polygon overlap ≥90% (unique both directions) for source summaries. Do not use nearest-centroid matches or treat unmatched surveys as zeros. The next full fit uses the same native congener carrier rows, excluding entire focal genus from direct interaction-source summaries, controls effort, and requires >=200 genus-island rows, >=30 islands and >=15 geographic blocks before inference. Direct interaction metrics are **not yet integrated** into v150 empirical driver fits; acquisition and support first.

No manuscript change. Active work remains in island-B.
