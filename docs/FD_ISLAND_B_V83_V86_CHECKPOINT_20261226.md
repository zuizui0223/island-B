# FD–island-B integration checkpoint (2026-12-26)

## Direct family contrast v86
Completed successfully: run [51953611171](https://github.com/zuizui0223/island-B/actions/runs/51953611171), artifact 17914513358. Code: c4f2764cbc6bd9a12bd9aeadb279217ecff21d6b (separate analysis branch).
Outcome is a species-level slope of recorded native occurrence probability against standardized log isolation within its recorded WCVP regions, controlling area, richness, environmental PCs and region. This is not a colonization/extinction rate. Predictor is standardized FD morphological redundancy; compare its slope between Fabaceae and other families, controlling bee richness and dispersal distance class, phylogenetic lambda fixed at 0.5. The two geographic panels overlap and are not independent replicates.

| FD panel | Region | Bee mode | Fabaceae / other species | Fabaceae minus others | 95% CI | Bee phylogenetic null p |
|---|---|---|---:|---:|---|---:|
| size_all | europe | all | 20 / 120 | -0.0071 | -0.0319 to 0.0177 | 0.52 |
| size_all | europe | noBombus | 20 / 120 | -0.0031 | -0.0274 to 0.0211 | 0.78 |
| size_all | europe | no4 | 20 / 120 | -0.0011 | -0.0349 to 0.0326 | 0.96 |
| size_all | north_midlatitude | all | 20 / 122 | -0.0096 | -0.0337 to 0.0146 | 0.275 |
| size_all | north_midlatitude | noBombus | 20 / 122 | -0.0048 | -0.0286 to 0.0190 | 0.615 |
| size_all | north_midlatitude | no4 | 20 / 122 | -0.0091 | -0.0425 to 0.0244 | 0.43 |
| size_measured | europe | all | 18 / 91 | -0.0110 | -0.0357 to 0.0137 | 0.36 |
| size_measured | europe | noBombus | 18 / 91 | -0.0096 | -0.0326 to 0.0135 | 0.535 |
| size_measured | europe | no4 | 18 / 91 | -0.0077 | -0.0368 to 0.0215 | 0.76 |
| size_measured | north_midlatitude | all | 18 / 93 | -0.0140 | -0.0378 to 0.0097 | 0.195 |
| size_measured | north_midlatitude | noBombus | 18 / 93 | -0.0121 | -0.0344 to 0.0102 | 0.315 |
| size_measured | north_midlatitude | no4 | 18 / 93 | -0.0149 | -0.0434 to 0.0136 | 0.32 |
| joint_measured | europe | all | 18 / 91 | -0.0112 | -0.0446 to 0.0221 | 0.465 |
| joint_measured | europe | noBombus | 18 / 91 | -0.0031 | -0.0334 to 0.0273 | 0.905 |
| joint_measured | europe | no4 | 18 / 91 | -0.0093 | -0.0296 to 0.0109 | 0.52 |
| joint_measured | north_midlatitude | all | 18 / 93 | -0.0145 | -0.0467 to 0.0177 | 0.21 |
| joint_measured | north_midlatitude | noBombus | 18 / 93 | -0.0085 | -0.0380 to 0.0210 | 0.575 |
| joint_measured | north_midlatitude | no4 | 18 / 93 | -0.0048 | -0.0246 to 0.0151 | 0.65 |

All 18 preexisting distance-model contrasts have intervals spanning zero. Negative point estimates are descriptive; neither general difference nor a Fabaceae-specific causal mechanism is demonstrated. Bilateral-only comparisons do not establish a difference; sign changes in some exclusions. Autonomous-selfing control does not pass group support, and Razanajatovo source was unavailable in v86. Do not equate SC with autonomous selfing. Morphological redundancy is not measured pollination effectiveness.

## v83 all-family replay
Original run [51952844655](https://github.com/zuizui0223/island-B/actions/runs/51952844655) completed FD aggregate computation and exact plant tree matching (155/170 eligible). Optional Europe PMC supplement returned non-ZIP and blocked island-stage analysis. Reuse its FD-only aggregate (artifact 17914286528, SHA256 9b4b436f23b085025d3ff9c92799aa5e8b57d073685d95016567d55639aacca1) rather than changing FD sample or rerunning it. Replay workflow 1369642ccc003e09e9ed067e2e90398ef9dae053; [run 51956348937](https://github.com/zuizui0223/island-B/actions/runs/51956348937) in progress at checkpoint. Optional controls are only admitted with vetted input hashes. Missing sources remain missing and do not cause a false full-adjustment claim. All-family, family-adjusted, bilateral/nonbilateral and separate reproductive control panels are retained. No manuscript update or main merge pending results.

## Next decision
Evaluate whether all-family redundancy association survives dispersal distance and within-family analysis; if no robust relationship, treat FD morphology and the island assembly filter as separate empirical results, not a demonstrated causal chain. Prioritize exact taxon-level reproductive assurance coverage and independent non-European visitor networks before further interaction model expansion.
