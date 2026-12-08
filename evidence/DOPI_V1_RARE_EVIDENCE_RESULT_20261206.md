# DoPI v1 rare-profile evidence intake — completed 6 December 2026

[Protocol](DOPI_RARE_EVIDENCE_INTAKE_PROTOCOL_20261206.md) | [Complete aggregate](DOPI_V1_RARE_EVIDENCE_AGGREGATE_20261206.json). [Run 47633999795](https://github.com/zuizui0223/island/actions/runs/47633999795), successful v1 job 146032770057, source commit `de1e342c9c8370803316b44a57ea529f4996ec3a`. The frozen original B inputs and v1 concordance data, synthetic evidence/matching fixtures and published DoPI v1 CSV identity were verified. Source checkout [464a940](https://github.com/globalbioticinteractions/dopi/tree/464a940165792e7e78038d609605243d10c5daf8), CSV 35,457,232 bytes, blob `02a7d2a273beab3b5bb6f512be879452d843b87c`, SHA256 `5f5451a58073d01dbddb1364e06c0990bd832206c128b166a3855a7f9b52ad7d`. Output artifact 15980987176, 3,007-byte ZIP, GitHub-reported SHA256 `06cff3e70691c3af25f8a36873cb36220d544692bcc9aeb10f20305d941734af`. Aggregate extracted from successful job stdout; artifact bytes not independently downloaded.

## Real coverage

Read 101,538 rows in the pinned source (one fewer than the 2022 paper's 101,539 reported total; do not adjust or infer the reason). 65,838 exact-binomial, source-cited species-pair records; 35,321 unique admitted record tuples. 788 repeated record-ID rows; no missing IDs. Duplicates are not treated as independent observations. The class-specific admitted row counts are 4,188/3,101/56,662/37/1,850 for classes 1/2/3/4/unresolved. There are 50,872 admitted rows with coordinates and event year; 14,799 also declare both plant and pollinator survey scopes as all.

| Roster / rarity | Reference plants | Cited plants | Cited profiles | Reference keys | Plants with coordinate + year | Plants with declared all/all |
|---|---:|---:|---:|---:|---:|---:|
| Original / all | 2,234 | 185 | 45 | 104 | 157 | 70 |
| Original / species-rare | 40 | 5 | 4 | 8 | 5 | 1 |
| Original / genus-rare | 69 | 7 | 6 | 9 | 7 | 1 |
| Concordant / all | 2,029 | 143 | 38 | 76 | 121 | 48 |
| Concordant / species-rare | 37 | 4 | 3 | 6 | 4 | 0 |
| Concordant / genus-rare | 60 | 5 | 4 | 7 | 5 | 0 |

| Roster / rarity | Class 1 directly demonstrated | Class 2 pollen carriage | Class 3 circumstantial | Class 4 nonpollinating | Unresolved |
|---|---:|---:|---:|---:|---:|
| Original / all | 11 | 62 | 181 | 3 | 19 |
| Original / species-rare | 0 | 3 | 4 | 0 | 0 |
| Original / genus-rare | 0 | 3 | 6 | 0 | 0 |
| Concordant / all | 9 | 47 | 140 | 2 | 12 |
| Concordant / species-rare | 0 | 3 | 3 | 0 | 0 |
| Concordant / genus-rare | 0 | 3 | 4 | 0 | 0 |

These are counts of plants with at least one admitted record in each publisher category, not mutually exclusive classes or independent validation of pollination effectiveness. Zero direct records for rare carriers means missing documented evidence under these filters, not biological nonpollination.

## Candidate locality and exact-degree support

For positive evidence classes 1–3, reference-coordinate-year grouping yields 1,722 record groups, 688 with at least five plant and five visitor species. 562 contain a B trait carrier. Five species-rare plants and six genus-rare plants occur in these candidates before matching; only two rare plants under either rarity definition in three groups and two reference keys after degree matching. Declared all/all scope gives 110 five-by-five reference-coordinate-year candidates and no rare carrier. The corresponding direct-evidence-only subset has two candidate groups and no rare carrier. All 36 fixed numerical candidate gates fail. No biological effect estimated. Even a passing numerical gate would not establish complete comparable webs.

DoPI v2 is separately requested in the same workflow; at the v1 result readback it remains in the download stage. Do not treat the v1 result as a v2 result or sum either with earlier network databases as independent observations. The original categorical island-B claim, failed primary and native-status/rights gates are unchanged.
