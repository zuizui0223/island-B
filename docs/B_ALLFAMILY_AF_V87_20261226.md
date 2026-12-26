# v83 result and v87 measured reproductive assurance (2026-12-26)

- v83 replay finished SUCCESS: [51956348937](https://github.com/zuizui0223/island-B/actions/runs/51956348937), artifact 17915762109.
- In the fixed northern-midlatitude panel (1274 islands), the broad body-size redundancy analysis has 142 species with plant covariance and dispersal distance; Europe subset 440 islands, 140 species. The response is the within-recorded-region species occurrence-probability isolation slope, not a direct census of all species or an extinction/colonization measure.
- All 18 distance-adjusted primary/sensitivity intervals include zero; no general support for redundancy x isolation. Both geographic panels overlap. Family-adjusted estimates also cross zero. The 2016 AF workbook was recovered with exact expected SHA256 and provided 785 mapped species for fruit-set AF and 260 for seeds-per-flower AF globally, but exact FD + tree + dispersal-distance overlap is only six and zero respectively (measured FD panels five and zero). Binary autonomous-selfing ledger also has imbalance: do not substitute SC or mating system for measured AF.

| FD panel | geography | visitor mode | species | beta (lambda .5) | 95% CI | bee phylogenetic null p |
|---|---|---|---:|---:|---|---:|
| size_all | europe | all | 140 | -0.004527 | -0.015722 to 0.006669 | 0.55 |
| size_all | europe | noBombus | 140 | -0.001849 | -0.013603 to 0.009906 | 0.84 |
| size_all | europe | no4 | 140 | 0.008573 | -0.002938 to 0.020083 | 0.22 |
| size_all | north_midlatitude | all | 142 | -0.000646 | -0.011618 to 0.010326 | 0.95 |
| size_all | north_midlatitude | noBombus | 142 | 0.000098 | -0.011430 to 0.011627 | 0.985 |
| size_all | north_midlatitude | no4 | 142 | 0.008629 | -0.002788 to 0.020047 | 0.265 |
| size_measured | europe | all | 109 | 0.000706 | -0.009748 to 0.011159 | 0.905 |
| size_measured | europe | noBombus | 109 | 0.002166 | -0.008389 to 0.012721 | 0.78 |
| size_measured | europe | no4 | 109 | 0.004776 | -0.008968 to 0.018519 | 0.705 |
| size_measured | north_midlatitude | all | 111 | 0.003313 | -0.006778 to 0.013404 | 0.545 |
| size_measured | north_midlatitude | noBombus | 111 | 0.003537 | -0.006673 to 0.013747 | 0.685 |
| size_measured | north_midlatitude | no4 | 111 | 0.004117 | -0.009298 to 0.017533 | 0.72 |
| joint_measured | europe | all | 109 | 0.005294 | -0.004758 to 0.015347 | 0.39 |
| joint_measured | europe | noBombus | 109 | 0.005669 | -0.004413 to 0.015751 | 0.425 |
| joint_measured | europe | no4 | 109 | 0.002603 | -0.007781 to 0.012987 | 0.67 |
| joint_measured | north_midlatitude | all | 111 | 0.003919 | -0.005793 to 0.013631 | 0.425 |
| joint_measured | north_midlatitude | noBombus | 111 | 0.001122 | -0.008676 to 0.010919 | 0.885 |
| joint_measured | north_midlatitude | no4 | 111 | -0.001745 | -0.011943 to 0.008453 | 0.63 |

## v87 final source expansion

Exact v83 FD aggregate reused. Reproductive experiments based on published treatment means, retained with source DOI, reproductive unit, treatment means and ratio:
- Koch et al. 2020, doi:10.1002/ece3.6884 Table 3: eight species.
- Romanian meadow, 2018, doi:10.1093/aobpla/ply068 Table 1: nine species.
- German grassland, 2022, doi:10.1002/ece3.8501 Appendix 2: two species.

19 study-species rows / 18 unique submitted plant names; exact literal match to fixed v83 coverage shows nine taxa (Anthriscus sylvestris, Ranunculus acris, Dianthus carthusianorum, Helianthemum nummularium, Hypericum perforatum, Lotus corniculatus, Scabiosa columbaria, Sonchus arvensis, Scabiosa ochroleuca). These candidate matches are not a nine-species increase in strict AF. Bagged / open-supplemented seeds per flower, per plant, fruit, capsule, head explicitly separated. Fruit/capsule/head conditional endpoints not pooled with total reproductive output. Strict AF primary; flower-level B/S fills absent strict seed ratio only for protocol-controlled exploratory model. Whole-plant/flower normalized ratios are separate sensitivity with unit indicator. 2018 Dryad and 2025 Figshare GloPL-derived sources undergo schema/provenance audit, not automatic AF imputation. Official PMC cloud path and pinned original fallback.

Final v87 workflow: [51957717198](https://github.com/zuizui0223/island-B/actions/runs/51957717198), commit 6ef73f0f94882579849deebdfb9bc07e73d663aa; earlier run 51957332991 uses initial Koch-only code; intermediate 4888784 model had invalid protocol key, superseded, do not use. Strict AF panels require >=20 species, >=10 genera plus >=8 residual df, variation and full rank. If insufficient, report support stop. Same-species reduced dispersal model, PGLS lambda sensitivity, plant genus omission, visitor phylogenetic null and spatial-block omission, with AF moderation as secondary; no result pending computation.

No claim of measured effectiveness, autonomous fertilization versus apomixis or genetic selfing rate. Main/manuscript unchanged.
