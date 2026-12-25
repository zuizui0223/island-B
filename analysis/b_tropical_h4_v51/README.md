# v51 H4d: reproductive biology (exploratory)
Protocol frozen at 5902aff37506f982618fe9493d34ae34c7cd7e90 before fitting. Same 848 islands, 2234 direct floral species, 100 profiles, 11,187 tropical / 131,971 northern candidate island-genus rows and five mainland donors; no changes to v48/v49 independent flora gate or manuscript.

Direct species ledger exact accepted names, resolved medium/high direct evidence. Compatibility (SC/SI) 6,726 species (151 excluded), mating style 3,003 (47 excluded), autonomous selfing 1,461 (134 excluded). Delayed autonomous selfing grouped with autonomous; mixed-variable/conflicting states excluded. Ledger observations are direct evidence classifications, not necessarily a statistically independent source or standardized experimental protocol. No use of floral morphology to impute reproductive traits. We cannot equate compatibility, mating system, autonomy, pollination contribution or dispersal. The external Rodger et al. (2021) empirical pollinator contribution dataset (https://doi.org/10.6084/m9.figshare.14607882) was not locally retrieved (HTTP 403); not included in fit. CI separately inventories metadata, not a biological test of pollinator dependency.

Within five-donor raw mainland candidates, exact species matches aggregate by genus. Unknowns zero-coded with explicit trait coverage and logcount, not biological absence. Baseline includes v50 expanded dispersal, growth and wood predictors plus all three reproductive documentation measures. Add compatibility+mating, autonomy or both, with fixed v50 fitting and permutation machinery, separately by region and block/first source. Held-out log loss and Brier assess recorded genus representation, not true colonization. Neighborhood gap reported as pp; positive increment = reduced residual relative to v51 baseline. Regional mean paired increments use approximate conservative max-cluster SE intervals, not full model/training uncertainty. No causal partition of colonization, persistence, recording; no formal regional interaction test.

## Tropical results (pp)
| Holdout | Baseline residual | Compatibility/mating | Autonomy | All reproductive traits | All increment [95% interval] |
|---|---:|---:|---:|---:|---:|
| block | 3.667 | 3.985 | 3.618 | 3.914 | -0.246 [-0.478,-0.014] |
| source | 3.660 | 4.008 | 3.615 | 3.907 | -0.248 [-0.474,-0.021] |

Uniform residual +4.478 [2.293,6.662]. All-reproductive residual +3.914 [1.843,5.984] and +3.907 [1.838,5.977]. Compatibility/mating increment -0.318 [-0.513,-0.123] and -0.348 [-0.544,-0.152]; autonomy +0.049 [-0.031,0.129] and +0.045 [-0.034,0.123]. All models improve log loss and Brier over baseline in both holdouts; all-reproductive log loss 0.526698 -> 0.523780 and 0.529797 -> 0.526924. Yet reproductive traits do not explain the tropical deficit; they make the expected gap smaller. Baseline is not identical to v50 combined because it also includes reproductive documentation covariates. No evidence of biological absence of a reproductive filter.

## Northern contrast
All-reproductive residual 0.470 [-1.481,2.421] and 0.524 [-1.424,2.471]; increments +0.334 [0.224,0.444] and +0.335 [0.215,0.455]. Compatibility/mating and autonomy each positive in both holdouts. All-reproductive log loss 0.503644 -> 0.499002 and 0.505885 -> 0.501079. This is a descriptive contrasting direction, not an independently tested region-by-trait interaction.

## Coverage and unresolved bias
Candidate raw-species coverage weighted over island-genus rows (not unique global species):
| Trait | Tropical | Northern |
|---|---:|---:|
| compatibility | 10.38% | 40.52% |
| mating | 3.12% | 41.07% |
| autonomy | 3.22% | 5.76% |

Tropical genus rows with any observation: 44.71%, 21.10%, 22.42%, respectively. North 89.88%, 88.90%, 30.79%. Strongly unequal representation and possible trait-dependent recording remain; controlling coverage/count cannot correct unmeasured missing-not-at-random mechanisms. Independent flora gate remains unmet. H4d measured reproductive traits do not account for residual under this protocol, but this is not a rejection of reproductive assurance or pollinator dependence as mechanisms. Next test empirical pollinator exclusion data with explicit coverage; independent flora validation is still mandatory for causal interpretation.

## Replay and CI
Owner-local replay: use identical verified v49 pickle and archive, v50 expanded cache and Jin CSV. No private records in GitHub.
```sh
python analysis/b_tropical_h4_v51/run.py --private-pickle PRIVATE_PICKLE --archive PRIVATE_ARCHIVE --cache PRIVATE_CACHE --jin-file PRIVATE_JIN_CSV --output PRIVATE_OUTPUT
```
CI runs synthetic exact sampler and reproductive coding fixtures, checks hash/cohort/coverage/algebra against frozen aggregate outputs, and saves artifacts. It does **not** rerun the protected raw data fit. A separate Actions job probes public source metadata without treating source availability as evidence of a result.
