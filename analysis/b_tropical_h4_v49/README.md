# v49 tropical H4a: mainland genus prevalence is insufficient (exploratory)

Frozen protocol: b47d52d856a8e2ee2a42d2d53ddd038ebcb57dfa. No manuscript or v47/v48 changes. Original archive SHA256 and CRC plus five protected input-member digests validated by v47 prepare.py; fresh reconstruction 2,234 direct three-axis species, 100 profiles, 848 original islands (106 tropical, 742 northern midlatitude). Owner-local only; no island IDs, species records, or private input exported.

## H4a results
Five-fold spatial-block and first-donor-group holdouts, fitted separately by region. Response: recorded presence of a candidate genus among the frozen direct-trait species, not native establishment. Baseline: candidate direct-trait and raw checklist genus species richness, recorded island roster size, island direct-trait and origin documentation coverage, mainland direct-trait coverage, area, isolation and climate PCs. Full: add log(1 + number of other mainland GIFT entities containing the genus), excluding all five focal donor entities from its computation. 748 mainland entities in archived raw lists, not equal-area grids or range area. One island had missing climate PCs, imputed using training-fold medians with missingness indicators. Standardized logistic regression fixed C=1, no floral neighbourhood outcome in fitting. Candidate genus richness and coverage remain record-dependent.

| Tropical | Uniform genus identity residual | Baseline residual | Prevalence-weighted residual | Prevalence increment vs baseline |
|---|---:|---:|---:|---:|
| Spatial block | 4.478 [2.293,6.662] | 4.418 [2.206,6.629] | 4.391 [2.221,6.561] | 0.027 [-0.205,0.258] |
| First donor | 4.478 [2.293,6.662] | 4.421 [2.204,6.637] | 4.379 [2.201,6.557] | 0.041 [-0.188,0.271] |

All units percentage points. Tropical log loss decreases from 0.54280 to 0.54091 (block) and 0.54778 to 0.54544 (source); Brier similarly improves. In northern midlatitude, weighted residual 0.906 and 0.914 pp, intervals overlap zero. The prevalence model is insufficient to explain the tropical deficit: both residual intervals wholly above +2 pp, despite improved genus representation prediction. More than 97% of occupied tropical genera and 96% of retained species lie in strata with variable counts (mobility, not actual swap frequency).

Conditioned odds sampler draws exact fixed-size occupied genus subsets proportional to products of held-out odds within each equal candidate-richness stratum via log-space elementary symmetric dynamic programming; then assigns positive observed counts uniformly to those genera. Thus totals, occupied genera, zeros, count multiset and candidate sizes are retained exactly. Within-genus missing probability is analytic hypergeometric (v47). 512 independent draws per island and weighted model, independent seeds; mean per-island MCSE ~0.33 pp tropical, ~0.23 north. Cluster-conservative interval uses larger of spatial-block and first-source cluster SE (approximate, conditional on fitted cross-validation predictions; does not propagate training uncertainty). Exhaustive small-case fixture tests probability distribution and expected zero-hit gap. Frozen uniform identity null reproduces v48 exactly.

## Documentation gate remains unmet
The independent native flora audit could not be established. A-Islands (https://doi.org/10.5281/zenodo.10775809) is a relevant Australian dataset but access to the Zenodo API returned HTTP 403. GIFT public metadata and species checklist endpoints were fetched successfully (82,416 metadata rows; 96/96 selected lists retrieved). We supplement with a **provisional roster audit**, NOT independent native-status validation: original archived status_source is GIFT_origin+WCVP_endemism. Moreover, matched scope is unique centroid/area candidate, not verified polygon overlap; accepted species names exact-matched without synonym reconciliation. List types restricted to Flora, Checklist, Survey, Catalogue, Report; suitable individual islands and native-capable vascular plant scopes; no outcomes used to select candidates. Matching rule: mutual unique candidate within 0.8–1.25 area ratio and min(30,max(5,0.1 sqrt(area))) km centroid distance. All list native rows (native=1) pooled. GIFT API index2.0.php current snapshot, not guaranteed version 3.2; raw response cache owner-local. Source documentation: https://biogeomacro.github.io/GIFT/articles/web_only/GIFT_API.html.

| Region | Provisional islands | Blocks / donors | Native flora species in full recorded roster, median | Native flora species with direct 3-axis profile, median |
|---|---:|---:|---:|---:|
| Tropical | 21 | 13 / 13 | 67.86% | 1.36% |
| North | 44 | 19 / 17 | 77.63% | 7.86% |

These percentages are exact-name overlaps with a supplemental list; they are not unbiased estimates of true inventory completeness. Roster recall uses full recorded roster including unresolved origins; native recall uses explicitly native records and is not independent. Trait coverage uses all native checklist names, denominator different from v48. No independent verified subset, AUDIT.csv records zero; tropical provisional n=21 is below frozen n>=30 regardless. No confirmation of biological establishment mechanisms, no manuscript promotion. H4b-d not run.

## Replay
Owner-local: reconstruct via analysis/b_genus_structure_v47/prepare.py ARCHIVE PRIVATE_PICKLE (fresh path). Run v49 as:
```sh
python analysis/b_tropical_h4_v49/run.py --private-pickle PRIVATE_PICKLE --archive ARCHIVE --output PRIVATE_OUTPUT
python analysis/b_tropical_h4_v49/gift_roster_audit.py PRIVATE_PICKLE ARCHIVE PRIVATE_CACHE PRIVATE_OUTPUT
```
Create private output/cache directories first. Optional --independent-native CSV requires reviewed island_id, accepted_species, source, independence_verified, island_scope_verified, native_scope_verified fields; accepted names must already be harmonized to frozen backbone, and flags must come from source and geographic scope review independent of outcome. Verified subsets must be reported separately; minimum 30 tropical islands/10 blocks/10 first-source groups is necessary, not sufficient for confirmation. No raw or private row-level data in Actions. CI tests synthetic sampler and verifies aggregate files and arithmetic, not a second biological rerun.
