# v50 H4b/c: dispersal, growth form and woodiness (exploratory)

Fixed protocol commits 65dded63640e8a1532763808b94b15c5be4387f0 and 010bcec0339c76eaf801b7478f16f71005112048 precede the respective outcomes. v49 and v48 retained unchanged. No manuscript promotion; independent native documentation gate remains not met. Same owner-local verified archive, frozen 848 islands and candidate genus structure, 2234 direct floral species and 100 reference profiles, 106 tropical and 742 northern midlatitude islands. Same 11,187 tropical and 131,971 northern candidate island-genus rows and same first five donors.

## Sources and methods
GIFT public API species/traits lookup, 335,720 unique current work IDs. Trait IDs 3.3.1 dispersal, 1.2.1 growth form, 1.1.1 woodiness; biasref=0, biasderiv=0, source agreement >=0.66, known labels only; exact species names mapped through current work-ID crosswalk, no inferred assignments from floral phenotype. Crosswalk and trait digests in each TRAIT_SOURCE.csv. GIFT 8,632 dispersal, 187,476 growth form and 208,145 woodiness accepted names. Selection filters flagged biased resources/derivations; does not guarantee all underlying observations are direct measurements or independent. GIFT API documentation: https://biogeomacro.github.io/GIFT/reference/GIFT_traits.html.

Expanded dispersal: Jin et al. (2026), New Phytologist, DOI 10.1111/nph.70967, https://github.com/jinlu01/Seed_dispersal_mode/blob/main/SeedData.csv. 35,131 unique accepted names with explicit four-mode categories; overlap 5,350 names, 1,502 conflicts excluded from the union. Expanded map 36,911 accepted names. Sources may overlap; this is a coverage sensitivity, not independent replication. No source records re-exported.

Raw candidate mainland species were grouped by genus separately for each island's five donors. Within genus known composition fractions and measured counts/coverage computed without floral outcome. Missing values coded zeros with coverage/count explicitly controlled; they are not interpreted as biological zeros. Coverage-only baseline extends v49 prevalence with all three trait measurement coverage and log count predictors; other models add dispersal fractions, growth+woodiness fractions, or both. Fixed C=1, five-fold CV separately by region and spatial block or first donor, training-fold preprocessing. Compositional predictors are collinear; individual standardized ridge coefficients are descriptive, not independent causal effects. Prediction target is recorded representation of a genus among the fixed floral reference, not actual native colonization. Measured trait coverage is a proxy of potentially nonrandom data availability.

Conditional weighted assignment uses exact odds-weighted subset DP from v49; positive counts assigned uniformly within same candidate-richness strata. Analytic hypergeometric no-hit terms cached; regression fixture confirms exactly the same result and MCSE as v49 for same seed. 512 draws per island per model, common random numbers between models; original random-genus identity null reproduced using v49 seeds. Regional mean paired increments relative to coverage-only; approximate 95% cluster intervals use max spatial/first-donor cluster SE, do not capture training/model uncertainty. No island or species rows exported.

## GIFT-only results (percentage points)
| Tropical holdout | coverage only residual | dispersal residual | growth/wood residual | combined residual | combined increment |
|---|---:|---:|---:|---:|---:|
| block | 3.863 | 3.550 | 3.336 | 3.046 [0.920,5.172] | 0.817 [0.595,1.040] |
| first source | 3.921 | 3.628 | 3.415 | 3.129 [1.000,5.258] | 0.793 [0.571,1.014] |

Both tropical holdouts show smaller log loss and Brier score for combined vs coverage-only. Dispersal and growth/wood increments positive separately. Combined does not pass +/-2 pp sufficiency, residual intervals remain positive. North's combined residual 0.828 and 0.879 pp, intervals overlap zero; dispersal worsens held-out log loss compared to coverage-only in north. No formal region-by-trait contrast claimed (regional models separately).
Tropical candidate raw-species coverage weighted over candidate genus rows: dispersal 9.25%, growth 61.56%, woodiness 70.29%. Northern: 29.01%, 58.32%, 61.32%. Low tropical dispersal coverage motivates prespecified expanded sensitivity.

## Expanded dispersal results (percentage points)
| Tropical holdout | coverage only residual | dispersal residual | growth/wood residual | combined residual | combined increment |
|---|---:|---:|---:|---:|---:|
| block | 3.777 | 3.907 | 3.282 | 3.465 [1.365,5.566] | 0.312 [0.018,0.606] |
| first source | 3.797 | 3.895 | 3.335 | 3.491 [1.387,5.594] | 0.306 [0.010,0.602] |

Dispersal raw-species coverage increases from 9.25% to 24.89% in tropical genus rows (genus rows with any dispersal measure 45.12% to 72.66%), from 29.01% to 53.09% northern. Coverage is still incomplete and weighted across candidate island-genus rows, not unique global species.
The dispersal increment vs coverage-only changes to -0.130 [-0.483,0.224] (block), -0.098 [-0.437,0.241] (source). Thus the positive GIFT-only neighbourhood explanation is not robust to expanded measurement. Nevertheless dispersal improves tropical genus log loss (0.53422 to 0.52855 block; 0.53721 to 0.53219 source); better genus prediction does not guarantee explaining rare floral neighborhoods. Growth/wood-only increment +0.495 [0.326,0.664] and +0.462 [0.290,0.635] replicates GIFT-only direction; growth/wood-only log loss slightly worsens on block and improves trivially on source, so the joint sufficiency/predictive support criterion is not met. Combined improves genus prediction, but leaves positive residual; combined is less effective for neighborhood residual than growth/wood alone in expanded data. North combined residual +0.775 and +0.844 pp with intervals overlapping zero. No formal region difference test. These are conditional exploratory associations, not evidence of causal dispersal limitation, especially with incomplete and non-independent native documentation. Next mechanism H4d: independently measured breeding system/self-compatibility and interaction-dependence, accounting for coverage and preserving fixed cohorts. No floral-trait-derived predictors.

## Replay
Owner-local: restore frozen v47 pickle as in v49; create private cache and output directories. Run `fetch_traits.py CACHE` and `fetch_species.py CACHE` in this directory. API results can change; reuse owner-local response cache and compare hashes in TRAIT_SOURCE.csv. Retrieve cited Jin SeedData.csv to owner-local path and check hash. 
```sh
python analysis/b_tropical_h4_v50/run.py --private-pickle PRIVATE_PICKLE --archive PRIVATE_ARCHIVE --cache PRIVATE_CACHE --output PRIVATE_GIFT_OUTPUT
python analysis/b_tropical_h4_v50/run.py --private-pickle PRIVATE_PICKLE --archive PRIVATE_ARCHIVE --cache PRIVATE_CACHE --output PRIVATE_EXPANDED_OUTPUT --jin-file PRIVATE_JIN_CSV
```
CI synthetic tests and verification of aggregate data, digests, cohort sizes and algebraic identities; not a biological rerun. No change to manuscript.
