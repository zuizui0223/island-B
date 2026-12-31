# B v182: observed-network recovery and additional source-coded autofertility
Exploratory extension of v181, maintaining its fixed 5,424 sister-pair-by-region rows (two distance definitions), within-region occupancy support and exclusion of focal genera from contextual metrics. No release or main-branch change.

## Source expansion
- Figshare DOI 10.6084/m9.figshare.27123633.v1: 2,633 pollen-supplementation experiment records; source-coded binary AF (bagged/supplemented ratio >=0.2 or author-stated), not raw numeric AF. Exact accepted-binomial matching, conflicting species removed; 1,020 unambiguous species, 330 in native roster, 66 focal species. Reuses pollen-limitation evidence; not an independent experimental replication.
- Previously excluded EMLN rows: re-admit only exact binomial plant/visitor labels, native plant in precisely located island, unique guild in non-EMLN registry, positive record, no higher-rank verification promoted. 178 newly usable distinct local links over 7 islands, 333 islands unchanged. These are recovered observations in existing studies, not newly independent archipelagos.
- Ogasawara frequency analysis includes explicit morphotype-level guilds; native plant support only on Chichijima (541/554 visits classified); no same-plant between-island contrast under fixed roster. Dryad/PMC source fetches unsuccessful (see acquisition receipt).

## Results
- Expanded local matched species contexts: 328/435 at 250/500 km, unchanged count; 6 informative independent geographic blocks per definition, below v181's 8-block interaction gate. Observed minus matched projected within-island guild diversity -0.168/-0.186, partner identity turnover +0.305/+0.277, functional turnover +0.083/+0.095 (both intervals cross zero). Descriptive, not independently replicated evidence.
- Both sister species source-coded AF: 2/4 pair-region rows, only 1/3 novel relative to numeric AF. No fitted focal interactions.
- Matched projected contextual AF comparisons: interaction between functional turnover and regional AF fraction for standardized geography excess minus color distance is -0.245/+0.355 at 250/500 km; minus global guild distance -0.140/-0.024; none Holm-supported. Climate contrast +0.235/+0.649 (500 km Holm p=.0205); existing numeric AF on same 500 km rows also positive (+0.457, nominal p=.0037). Scale sensitivity and non-independence preclude a mechanistic finding. Does not establish the hypothesized association of direct pollinator differentiation with reproductive isolation.

## Reproduction
Acquisition workflow downloads public workbook and records checksum; owner-side scripts recover source rows and run the model. Aggregate replay workflow verifies coefficient/CI/p values, contrast identities, Holm, and exact shared-partner null. Private row-level data remain in encrypted owner checkpoint; repository contains code and aggregate moments only. This workflow does not execute private ingestion or independently test raw-source validity.
