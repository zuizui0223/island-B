# v66 verified result: stop at support gate
Actions run 51879305515 (commit 00b84b03c90364eb32279d5af78edd0b91b87009), artifact 17885550700. Public pinned inputs, dated empirical Cai et al. tree hash, covariance/OLS equivalence, region-native reconstruction and support audit all succeeded. No biological slope fitted.

| Set | species | known mode | hydro species | hydro genera | bilateral | radial |
|---|---:|---:|---:|---:|---:|---:|
| R eligibility before tree | 637 | 224 | 19 | 16 | 394 | 126 |
| Tree + known mode | 110 | 110 | 14 | 11 | 77 | 22 |
| Tree + mode + symmetry | 99 | 99 | 11 | 11 | 77 | 22 |

R gate requires >=150 matched species and >=20 hydrochorous species; fails both (110,14). Even before phylogenetic matching only 19 hydrochorous species have eligible regional occurrence representation. F requires >=100 species and >=15 hydro species; fails both (99,11). MODELS.csv intentionally empty; DECISION.json R_support=false,F_support=false. No island composition estimate. This is insufficient support, not evidence against hydrochory or phylogenetic conservation.

Next data task: taxonomically harmonize Jin Accepted_Name and empirical tree tips against full WCVP accepted-name/synonym registry (not just original names found in GBIF), and independently expand species-level dispersal evidence, distinguishing marine flotation from freshwater hydrochory; retain current eligibility and support gates, do not graft unsampled species for the primary analysis. Recheck support before any estimated outcomes. No manuscript changes.