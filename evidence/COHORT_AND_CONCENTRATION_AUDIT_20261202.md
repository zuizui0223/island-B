# Cohort and concentration audit — 2 December 2026

## Exact original nominal-diversity aggregate

Run https://github.com/zuizui0223/island/actions/runs/43339791418, job 131604935925; artifact 13998858022. Actual downloaded ZIP SHA256 8a38389168f22964c010015b9483e819c426d2b082d8ff3b6e9dcc829284eecb; CRC passed. Single JSON member floral_functional_guild_impact_aggregate.json SHA256 7783549b87382e38c65ce2091122ae6d934b455119f6770e12da1caa4c280139. Original report blob e054d1e94f08f4f37d22b75c103d38adb4e5086e. The original job log separately reports 928 eligible islands and the regional source-comparable counts.

| Region | Island eligible | Source comparable | Regional spatial-block count in report |
|---|---:|---:|---:|
| Northern midlatitude | 743 | 743 | 53 |
| Northern high latitude | 53 | 53 | 7 |
| Tropical | 106 | 106 | 42 |
| Southern extratropical | 26 | 24 | 13 |
| Total | 928 | 926 | Not additive as an independent-sample claim |

Original JSON distinguishes n_islands and n_source_comparable within the all_recorded scope. Thus 26 is the southern island-side eligibility count; 24 is the source-comparison count. The two missing source-comparable cases explain the entire discrepancy. Original estimates are unchanged. 2,234 complete species, 87 native-eligible islands, equal-30 rarefaction and 30 draws unchanged. This audit does not reconstruct island identities or prove that every historical input can be replayed.

## Exact concentration definition

Original PR321 and report at 506ea1f6792d9bf63cfdd3b6ec0daafddbff2f04, results/floral_space_20261106/README.md blob a700deeccd97ba17f718dd4af40f98f14ac33257; permutation_summary.csv blob b0cfa4c16f9dc82c586b994c6caedfa5d3db2e89; permutation_manifest.json blob 6245e8d0fb3273c93785d562dde2353ef13b2a17.

This is a two-trait colour–form analysis, not the 2,234-species triple-complete study. A profile is the recorded colour-state set paired with the recorded form-state set. The Direct single-state analysis excludes multistate records and requires ≥50 complete taxon-name units per island. Statistic = median across eligible islands of n_profiles / fixed analytic expected_profiles_genus_pool. The expectations use finite sampling without replacement within the regional complete-taxon genus pools, including taxa on below-threshold islands. 999 joint permutations reassign whole profiles within genus with one coherent taxon assignment across islands. The fixed family has 16 scope×region slots and BH adjustment. The Direct northern-midlatitude row has 669 islands, 2,660 names, 1,023 genera, 289 permutable genera, observed ratio 0.8854385775292919, null median 0.9998055889739174, null 2.5–97.5 percentiles 0.949994783750595–1.0476003422254105, two-sided p 0.002, BH q 0.016. Relative to the null median the observed ratio is -11.439%. The null interval is a randomization reference distribution, not an effect confidence interval. Multistate-inclusive scopes are unsupported after BH. These overlapping evidence scopes are not independent replications, and reduced richness does not demonstrate historical convergence or pollinator selection.

## Disposition

Both previously unresolved descriptions corrected in B author-review prose and figure plan documentation. The original migrated files and source evidence remain traceable at the pinned commits. Original mixed aggregate is kept under island custody; no raw or mixed biological rows transferred to B. No new model or protected-source replay, and no rights or submission authorization. The next empirical gate is original replay followed by the already specified same-island, same-k genus-identity comparison; the five main figures have not yet been generated.
