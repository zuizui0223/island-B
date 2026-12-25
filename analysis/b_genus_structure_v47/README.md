# v47 result: candidate genus identity, not solely count architecture

Frozen protocol commit d88be21c18c51411f9f621ebb24bfda322761735 predates new outcomes. Owner-local input restored from two owner-only Drive backup parts; both recorded part SHA256s and combined 105,740,636-byte archive SHA256 matched. CRC and five member digests passed. The standalone prepare.py reconstructs all v9 prepared components exactly (IDs, matrices, sets, cohort, metadata and donors). No private inputs or row-level data exported. Main v46 manuscript remains unchanged.

## Primary results (pp, island-equal, approximate 95% cluster intervals)

| Region | Observed | Uniform species | Random genus identity | Residual vs random genus identity | Residual vs fixed observed genera |
|---|---:|---:|---:|---:|---:|
| North (742) | 18.97 | 18.99 | 18.05 | +0.93 [-0.96,2.81] | +0.27 [-0.34,0.88] |
| Tropical (106) | 29.15 | 24.73 | 24.68 | +4.48 [2.29,6.66] | -0.14 [-0.56,0.28] |

Tropical random-genus increment relative to uniform = -0.06 [-1.16,1.04]; direct tropical-minus-north residual = +3.55 [0.89,6.21]. Regional observed, uniform and fixed-genus means reproduced to absolute tolerance 1e-8 from v37. Randomization fixes shared species n, occupied G and exact candidate genus sizes and permutes observed genus counts only within identical-size classes. Tropical movable occupied genera 97.05%, shared species in movable strata 96.31%; north 91.52%,85.91%. These are proportions in variable-count strata, not probabilities that every assignment changes. Regional difference between independent MC seed means <0.005 pp. The practical-interval criterion ±2 pp is not met in the tropics; the remaining interval is wholly positive. Reject sufficiency of this restricted count-architecture null, not all possible stochastic genus assembly models.

## Structure and associations

Mean supporting genera (rare/common): north 15.10/49.98; tropical 9.72/32.58. Raw HHI rare-minus-common is larger tropical (.2333 vs .1877; difference +.0456 [.0157,.0755]), but after subtracting hypergeometric expected HHI conditional on supporting species K and whole candidate-genus sizes, tropical rare-minus-common excess is *smaller* (.0251 vs .0404; difference -.0153 [-.0245,-.0062]). Effective supporting genus counts among rare profiles similar (8.11 vs 8.50); HHI is not a measure of pollination equivalence.

Within-island standardized excess-HHI slope of observed-minus-uniform miss, controlling log K and rare class: tropical +6.90 pp [4.80,9.01], north -1.42 [-3.50,.66]. Directional association with an already observed residual, conditional on fixed profiles, not independent prediction. Island-level interaction between missing genus fraction and excess-HHI gap: tropical -.34 [-2.04,1.37] (105 islands, one missing climate covariate), north +.17 [-.56,.90] (742); no directional support for interaction. Missing genus main effect: tropical -.50 [-9.40,8.41], north +5.22 [.13,10.30]. All exploratory conditional associations; no causal inference and no multiple-testing adjustment.

## Decision

The tropical excess requires more than this random genus count architecture. It is associated with *which* genera are represented, or with unmeasured sampling/source effects correlated with those identities. This does not establish selective colonization failure, ecological filtering or historical loss. Next test, if pursued, must distinguish genus availability/pool prevalence, dispersal, growth form and mating-system predictors of representation without tuning the original trait outcome; retain an explicit completeness sensitivity. Stage 1 only, no stage 2 model fit.

## Reproduction

Owner-local (trusted original source; do not run with public CI credentials or upload the pickle):
```sh
python prepare.py /owner/private/original.zip /owner/private/v47.pkl
python run.py --private-pickle /owner/private/v47.pkl --output /owner/private/v47_aggregate.csv
```
The committed AGGREGATE.csv is from exact v9 preparation; standalone prepare.py has been verified to generate identical components. Python 3.12.16, NumPy 2.3.5, pandas 2.2.3 and SciPy 1.17.0; see frozen code. CI runs a synthetic exact-permutation fixture and aggregate integrity checks, not the original biological analysis. No GitHub raw-source transfer and no publication/data-release authorization implied.
