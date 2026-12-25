# v59: native-only replay of frozen v58
Original v58 parent: d671f2730130f73cc9fe92746a6c16cbaad4bb25. No change to v58 rules or manuscript.
Owner-local original archive SHA256 b7d7f357d9d4d93062abc4671f27434725f6e0da07c48c1c574c2b601c64f999; member fixed/canonical/input/chapter1_status_flora.csv.gz SHA256 6b5006322d15dd87aa3aad3b4dd050d4c6420485521be314ae511f39e05b859a. Column origin_status: native 150531, introduced 19442, unresolved 869784; 4505 islands in whole status table, 425 with confirmed native records. Unique island/species records, no missing native keys. Only native retained.
Public Git blobs (zuizui0223/island main):
- Wang symmetry 2e554b82ff1ec20b578b30889ca7130134585622
- geography 04fb3a8e8a1f7fb44b37231cee85b1989a366844
- island metrics 24728f235ca5e92c03f2df73a8346bb057a83e35
All three local files match Git blob hashes.
Original run.py blob fa7b187652a8d1c42b4034a3c75dccee2ca409e6. The native branch of load() replaces (does not intersect with) occurrence data with status-native records. Consequently a header-only occurrence file (island_id,species) is sufficient for native replay; not valid for all-records analysis. This is a status-table flora estimand, not necessarily a nested subset of the later public occurrence roster. statsmodels absent locally; native_replay substitutes mathematically equivalent NumPy/SciPy OLS block-cluster sandwich with finite sample correction and t(G-1); CI tests equivalence against original statsmodels fit on fixtures. All input rows remain local; CI verifies numerical implementation and aggregate outputs, not private-data reproduction.

## Frozen pooled primary (30+ scored species)
347 islands, 90 blocks: legume_all -0.99298 pp [-1.67300,-0.31296] per SD isolation = **PASS for recorded natives**. Bilateral -0.94076 [-2.44409,0.56257] = unresolved (neither equivalence nor decline). Sensitivity 100+ (224 islands,64 blocks): legume_all -0.61230 [-1.28155,0.05694], inconclusive; bilateral also unresolved. No individual regional effect is inferred from pooled significance.
Coverage audit: mean resolved origin share 57.6% nearest quartile vs 45.8% farthest among 347 analyzed islands. All status-table records unresolved 83.65%; geographic and lineage ascertainment may be nonrandom. Do not conclude colonization filtering or true native flora proportions from this evidence. The fixed gate passes, but independent flora completeness and within-island taxonomic coverage remain unresolved. Prior connectivity/fragmentation gates remain failed; no assumption that all Fabaceae are butterfly-shaped.
