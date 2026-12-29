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

## v150.1 — actual independent animal and interaction measurements, exact geography and common carrier tests

Run [52541651582](https://github.com/zuizui0223/island-B/actions/runs/52541651582) successfully refit the two whole-panel anonymous moment models and checked 2,970 coefficients/paired differences, as well as acquiring WOL and the pinned 262 MB Marshall archive. Exact encrypted source artifacts downloaded and byte-verified by the owner. The initial GloPL action recovered the exact bytes but extracted zero genera due to underscore-separated species names; corrected with explicit nonempty extraction assertion, exact source bytes independently retrieved and matched locally (no effect values changed).

| Source | Original support | Exact island match | Fitted common-carrier guild comparison |
|---|---|---|---|
| Marshall native bee checklist (CC BY 4.0, DOI 10.5281/zenodo.23222636) | 305 units, 289 eligible unique IDs | 225 islands at >=90% mutual area overlap | 625 island-genus rows, 49 islands |
| GloPL direct pollen supplementation (pinned 2,969 experiments) | 1,625 site-study-genus cells, 919 studies | 485 experiments, 103 studies, 37 islands | 114 rows, 8 islands, insufficient |
| Web of Life observed pollination links | 175 georeferenced networks; 174 with explicit observed plant-role links | 78 networks, 18 islands, 11,959 positive unique source network/plant/visitor links | 66 rows, 4 islands, insufficient |

The source-positive network records and GloPL supplement effects are real direct evidence, not predicted interactions. For the regression, remove every source record of the entire focal genus, require >=3 other-genus publications for GloPL and >=2 qualifying other-genus networks for WOL (>=20 positive classified links/network, >=50% classified), and preserve the common congener carrier and effort gates. Coordinate/status panel 226 rows/10 islands for GloPL and 125/5 for WOL; no effect fit because islands and geographic blocks fail. No survey non-record is treated as zero.

Marshall published native bee richness after record count >=10, coverage >=.5, and coverage adjustment is a separate animal-side predictor, not realized interactions. Same-support baseline vs added bee richness evaluated in 18 source-axis panels; 5 bee fits, one constant-response unsupported, all 12 WOL/GloPL fits unsupported. Two comparable primary estimates:

| Common carrier | n, islands | endemic count beta | absolute climate beta | excess climate beta | guild beta |
|---|---:|---:|---:|---:|---:|
| coordinate/status | 1,320; 65 | −.112 | +.045 | +.139 | — |
| reported guild | 625; 49 | −.080 | +.156 | +.279 | +.113 |
| strict guild | 369; 44 | +.119 | +.035 | +.162 | +.238 |

The availability-adjusted climate slope for bee richness in the reported guild panel has p=.000674, Holm=.04649 across 69 planned source/response slopes (unsupported counted p=1). Coordinate/status and strict guild slopes also positive at nominal p=.0168 and .0211; color unsupported and held-fold scores variable. Bee richness improves climate-excess spatial holdout MSE in 4/5 coordinate/status folds and 3/3 evaluable reported guild folds (+.070 and +.363 mean respectively), but does not improve predicted guild disparity on the reported panel (−.247). Strict guild prediction has only two supported folds; no broad extrapolation. The reported guild sample has just four documented endemic island-species rows and strict one, while coordinate/status has 431; direct count versus climate/functional contrasts are not supported across the 99 planned source-result contrasts. It is premature to attribute ecological partitioning to pollinators, and no realized visitor-network driver fit is supported. Source sampling/coverage do not eliminate shared geography or historical confounding.

`fit_external.py` and `match_external_geography.py` implement the private re-fit and exact source-geography crosswalk; `results/independent_source_results.json.gz` is the aggregate output, with authenticated source receipts and matching digests; `verify_external.py` validates support and all available paired coefficients in CI. There is no source-level position, raw interaction, species row, island ID, or key in the exported results. Corrected GloPL-only Action reacquisition avoids repeating the large already-authenticated bee and WOL transfers on every push. 
