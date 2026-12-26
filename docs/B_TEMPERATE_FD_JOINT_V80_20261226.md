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
