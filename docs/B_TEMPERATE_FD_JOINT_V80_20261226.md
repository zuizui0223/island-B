# v80 FD-only verified outcome — 2026-12-26

Source: [Actions run 51940839052](https://github.com/zuizui0223/island-B/actions/runs/51940839052), artifact B-v80-FD-only-aggregates 17909132173 (SHA256 fd9a1e596db0150d2f8d59d5dd9d14b14aab5093459a85cec7101ad9eee4c1fb). Code fc104b7e47c9ad72a2352ea56c29f4d3dc4c9456; upstream FD 6e53149fb2799e039891da502460f34ce8ede17f.

All size panel: 297 webs, 528 plant-web rows, 39 plants, 435 bee species. Matched size and joint panels: identical 242 webs, 406 plant-web rows, 31 plants, 156 bee species. The >=3 webs and >=2 sources FD-side rule retains 18 plant species in 10 named genera, before WCVP and island filters. Equal plant means below from FD_SPECIES.csv; source/web weighting already applied per plant. Percentages are proportions of recorded visitors with a different-genus recorded visitor within tolerance. This is morphological similarity, not measured functional substitution or pollination success.

| Mode | Matched size | Matched joint | Difference (percentage points) | Plants decreased / increased / tied | Spearman rank correlation |
|---|---:|---:|---:|---:|---:|
| All | 19.44% | 5.45% | -13.99 | 15/0/3 | 0.720 |
| noBombus | 18.83% | 5.94% | -12.88 | 15/0/3 | 0.762 |
| no4 (Bombus, Lasioglossum, Apis, Megachile) | 8.44% | 2.58% | -5.86 | 10/0/8 | 0.634 |

Tolerance 0.5 log2 sensitivity, same 18 plants: all 45.69% -> 25.92%; noBombus 42.51% -> 20.85%; no4 18.53% -> 11.76%. All 31 plant species at 0.25 log2: 21.48% -> 4.78%, 20.29% -> 6.14%, 8.12% -> 1.50% respectively. Descriptive, no CI or independent replicate claim. The joint criterion is geometrically nested in size-only, so decline itself is expected; species heterogeneity and changed ranking are the meaningful inputs to the island test. Lathyrus latifolius all mode 0.639 -> 0.056; Lotus corniculatus 0.447 -> 0.191.

Prior run 51939177729 completed FD computation but stopped on pinned raw input HTTP 503. Retry workflow now logs inputs, retries transient failures, uses alternate pinned raw URL, and uploads FD aggregates separately. As of this report the full island models were pending. Do not infer a joint isolation effect from this FD-only comparison. No manuscript or main branch changes.

## Island results recovered — run 51940839052 (success)

Artifact 17909711533, B-v80-aggregate-results. European temperate panel: 440 islands, 13 spatial blocks, 18 regions, 455 recorded native Fabaceae species. Northern midlatitudes: 1,274 islands, 67 blocks, 48 regions, 1,073 recorded native Fabaceae species. Matching FD species and plant tree reduces size-all to 15 species/9 genera and the two paired panels to 14 species/8 genera. The paired all-mode base PGLS (lambda .5; slope of regional recording probability per SD log isolation against standardized morphological redundancy):

| Region | Size-only matched coefficient (95% CI) | Joint coefficient (95% CI) |
|---|---|---|
| Europe | -0.01433 (-0.04083, 0.01217) | -0.00416 (-0.03190, 0.02357) |
| N midlatitude | -0.01087 (-0.03229, 0.01054) | -0.00306 (-0.02535, 0.01923) |

Europe, joint, controlling richness and predominant dispersal mode: all -0.00237 (-0.03116, 0.02643); noBombus +0.00992 (-0.02296, 0.04279); no4 -0.01892 (-0.04898, 0.01115). All encompass zero and bee phylogenetic null p >=0.485 in these three adjusted models. No robust positive isolation-by-redundancy interaction; no evidence of absence. Four-genus exclusion does not establish robustness. Full autonomous trait adjustment has only five tree-matched species, SC proxy seven, mating proxy three, so no full model. Spatial block jackknife not complete. Do not infer causal island colonization or true extinction.

The optional Razanajatovo XLSX transfer failed in this run (previous run retrieved pinned file). FloraVeg downloaded, SHA256 738d29a998e14eaf9bf19c5a8d92fbdcd7ba1aa36b1baf4893881faf2105955c, and schema revealed **two** distance columns: natural 1–6 and anthropogenic 7. The initial schema guard correctly declined ambiguous parsing. Follow-up 6b32065f36ead242f5195bf5ea983b3caac4fcd2 explicitly uses the natural distance column, drops noninteger/out-of-range codes rather than guessing subcode meanings, verifies hash, and retries the original AF source. Follow-up is not yet a result. Neither source is evidence of actual ocean crossing.

## Corrected natural dispersal distance run — 51941638543 (success)

Aggregate artifact 17908704405. FloraVeg 9376 accepted species, all 14 matched joint-panel tree tips and all 15 size-all tree tips matched. The original 2016 AF file remains unavailable in this run, autonomous selfing overlap remains 5; complete model remains gated.

| Region | Mode (joint) | Adjusted beta | 95% CI | Bee null p |
|---|---|---:|---|---:|
| Europe | all | +0.007805 | [-0.030147, +0.045758] | 0.605 |
| Europe | noBombus | +0.024179 | [-0.010861, +0.059219] | 0.470 |
| Europe | no4 | -0.007600 | [-0.059337, +0.044137] | 0.830 |
| N midlatitude | all | -0.000931 | [-0.033144, +0.031282] | 0.945 |
| N midlatitude | noBombus | +0.008609 | [-0.024093, +0.041312] | 0.665 |
| N midlatitude | no4 | -0.007742 | [-0.049532, +0.034048] | 0.750 |

All CIs straddle zero; genus omission ranges also cross zero except N midlatitude no4 range still crosses zero. No robust positive association. Natural dispersal class is an ordinal model-derived distance proxy, not ocean crossing. The next source audit uses Rodger et al. 2021, doi:10.1126/sciadv.abd3524, data doi:10.6084/m9.figshare.14607882. Pollinator exclusion versus open reproduction measures realized pollinator contribution, not autonomous selfing relative to cross-pollination; these must remain separate endpoints. Existing 15 tree-matched species fixed before source lookup, no island outcomes used in source selection. No raw island or manuscript export.

### v81 reproductive source intake

Runs 51942306625 and 51942445824 retrieved Figshare v1 (Global Pollinator Contribution Dataset and Associated Metadata and Analyses) and verified publisher file MD5 for S3_pc_publish.csv (1528 records, SHA256 38ffb9b6438e8e0f683c0f1504ff500c59603b641dcf6936e4e29f232bc66e6a) and S4 metadata. License field was not populated in API, so no redistribution of raw data. Confirmed taxon and genus.species are underscore-delimited binomials, and exact matching with underscore/period/space normalization returned zero of 15 fixed target species. Medicago arborea and Vicia villosa occur in relevant genera, but are not eligible fixed target species. Vicia villosa FD size-all has 1 web and 1 source only; do not admit by lowering gate after seeing availability. This is not an absence of pollinator dependence. Source audit artifact 17909278130. The original 2016 AF supplement is being retried via Europe PMC archived supplement and original publisher, requiring the existing pinned SHA. Run 51942580677 pending at record time. If no new coverage, broaden the FD bridge prospectively to all FD plant families with enough replicated webs, stratify by family and symmetry, and first audit available cross-source taxon counts. Do not generalize the Fabaceae results to all plants.

### Archived autofertility source recovered

Run 51942580677, artifact 17909997377, recovered the original 2016 supplementary workbook from Europe PMC PMC5095580 supplementaryFiles ZIP, member ncomms13313-s2.xlsx. SHA256 exactly matches predeclared cb17009ae65c4f6cb2d28b21239714782600d0904effa77c5635249d28e62fc0; 1890 rows. Exact binomial match to the fixed 15 tree-matched taxa found three rows, two with fruit-set autofertility (Anthyllis vulneraria, Vicia sativa), no seeds-per-flower autofertility. Trifolium repens present with both endpoints missing. Exact matches are an audit, not full WCVP synonym reconciliation; no expanded full regression is justified by this result. No zero or genus imputation. Prospective all-family replication/PC coverage audit started as run 51942847977, preserving >=3 webs and >=2 source groups, same mouth coverage and no4 roster criteria; no island outcomes used, not a fitted model. 

## v82 and v83 prospective all-family expansion
Run 51942847977 succeeded (artifact 17909424598). Fixed Fabaceae roster count remains 297 webs/528 rows. All-family FD candidate roster: 503 observed, 170 admitted size-only; 401 observed, 131 admitted measured-mouth. Size-only known family labels cover 32 distinct families (plus unknown); recorded symmetry codes 46 bilateral, 52 non-bilateral, 72 unknown. Joint measured 23 known families plus unknown; 38 bilateral, 34 non-bilateral, 59 unknown. Non-bilateral code is not automatically radial. PC source fetch hash verified but UTF-8 decoding failed; previous PC zero is invalid/missing, not true zero. Separate v83 replay run 51952631675 uses Latin1 and pinned archive AF source, does not change the cohort. Broad island model run 51952573617 uses exact FD V.PhyloMaker2 covariance and WCVP mapping, fixed v82 eligibility, natural dispersal distance and distinct reproductive endpoints, within-family and symmetry sensitivities. See analysis/b_allfamily_fd_v83/PROTOCOL.md. Results pending, no manuscript or main changes.

v83 coverage replay 51952631675 completed, artifact 17913029299. Exact-binomial PC overlap: 7/170 size-only, 7/131 joint. AF fruit-set overlap: 6/170 and 5/131; AF seeds/flower zero in both. This audit precedes WCVP synonym and tree screening. Data files both hash-verified; Latin1 parser. The v83 full run 51952573617 completed FD metrics in 572 webs, 3237 plant-web rows, 503 species; matched size/joint 437 webs, 2291 rows, 401 species; 435 total or 156 measured bees. It stopped on sparse original tree tip IDs (KeyError), not an ecological result. Fix 084abd290acec864bd91860200a228414ef3c1a7 constructs covariance from actual connected paths with internal or missing tip IDs excluded, and validates PSD/diagonal. Follow-up 51952844655 running; no completed island fit yet.
