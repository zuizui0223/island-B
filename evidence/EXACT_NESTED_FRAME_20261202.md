# Exact coverage and nested-frame diagnosis — 2 December 2026

Both source-custody jobs succeeded. The primary 40-draw test remains frozen and failed (0/2 regions); these are post-result numerical/sampling-frame diagnostics, not independent biological replications.

## Receipt

| Run | Source commit | Anonymous artifact | ZIP SHA256 | Inner JSON SHA256 |
|---|---|---|---|---|
| [46811366662](https://github.com/zuizui0223/island/actions/runs/46811366662) | a076dcec63887bebe3bcc947eb5c723e0a4a3e62 | 15570854660 | 93e65e66a34d5d3be423248aecd6b67d1704b073e198a7758d6b1bf81adbb979 | 03161ae72e90fc0ba5240695e0265d79f39165152835002c180e9a57c5e649b8 |
| [46811235311](https://github.com/zuizui0223/island/actions/runs/46811235311) | d14b8ded6f65cc29ee1c1a4b002137df7c24affa | 15571001766 | bf3683d141804d98dbd953174d28de99ca19acf44894148a7c4d5b6fe924a761 | 6a1a8c6a1060e1d26c7cb0d9d061427402e87d84971cf9388036ede25bfaaca6 |

Both downloaded archives have a single JSON member, valid CRC and matching ZIP SHA256. Original protected checkpoint 10058653212 and 2,234 Direct species/928 eligible islands; original literal-native eligibility 87. The exact expectation uses normalized elementary symmetric polynomial recursion over genus-level noncoverage probabilities; raw rare/common coverage is free of sampling Monte Carlo error, but still conditional on the recorded roster. Adjusted scores retain the frozen 399 reference draws and average two 1,000-draw estimates (seeds 20261203/20261204) of the distinct-profile-count adjustment. The complementary nested simulation uses 1,000 draws. Conditional 1,999 group bootstrap intervals are not multiplicity-corrected here.

## Exact common-cohort result

All values in percentage points, M minus U; U draws genera independently from the full island and donor rosters, M draws from the shared-genus frame. Report both block and first-source equal intervals. C5 and C8 denote eligible cohorts, not random subsets.

| Region and scope | Design | Islands / blocks / sources | Adjusted change (block, 95%) | Adjusted change (source, 95%) |
|---|---|---|---|---|
| Tropical broad | 5/C5 | 81/33/30 | +1.926 [−0.309,4.004] | +2.547 [−0.079,4.936] |
| Tropical broad | 5/C8 | 50/21/19 | +2.651 [0.221,5.055] | +3.275 [0.490,5.983] |
| Tropical broad | 8/C8 | 50/21/19 | +3.925 [0.802,6.805] | +4.524 [0.561,8.185] |
| Tropical broad | 8−5/C8 | 50/21/19 | +1.274 [0.295,2.366] | +1.249 [−0.148,2.581] |
| North midlat broad | 5/C5 | 733/50/63 | −0.402 [−1.635,0.793] | −0.144 [−1.211,1.021] |
| North midlat broad | 5/C8 | 714/46/57 | −0.773 [−2.080,0.497] | −0.522 [−1.596,0.557] |
| North midlat broad | 8/C8 | 714/46/57 | −0.747 [−2.420,0.885] | −0.349 [−1.671,0.998] |
| North midlat broad | 8−5/C8 | 714/46/57 | +0.026 [−0.379,0.488] | +0.172 [−0.168,0.517] |
| North midlat literal-native | 5/C5 | 67/16/23 | −2.196 [−3.524,−0.892] | −2.502 [−3.679,−1.294] |
| North midlat literal-native | 5/C8 | 66/15/22 | −2.023 [−3.335,−0.734] | −2.398 [−3.609,−1.205] |
| North midlat literal-native | 8/C8 | 66/15/22 | −2.138 [−3.975,−0.254] | −2.568 [−4.195,−0.900] |
| North midlat literal-native | 8−5/C8 | 66/15/22 | −0.115 [−0.717,0.510] | −0.170 [−0.667,0.422] |
| Tropical literal-native | 5/C5; 8/C8 | 14/8/7; 5/3/3 | nonestimable | nonestimable |

On the tropical C8 cohort, both 5 and 8 have positive conditional intervals under both groupings, but the actual size increment has a source interval spanning zero. The nested 1,000-draw result is similar: tropical block D5/C5 +1.915, D5/C8 +2.632, D8/C8 +3.730; cohort-selection component +0.717 [−1.214,2.635], size +1.098 [0.065,2.224]. Source-weighted selection +0.704 [−1.105,2.668], size +1.112 [−0.263,2.466]. Neither component is consistently established across both groupings. Exact-method tropical n8 block adjusted estimates by seed +3.926/+3.924 pt. The old 40-draw tropical n8 estimate +4.651 is not the more precise estimate.

## Exact side-specific tropical broad C8 / n8

| Metric | Island M−U (block, 95%) | Donor M−U (block, 95%) | Net difference of changes (block, 95%) |
|---|---|---|---|
| Rare | −2.375 [−5.023,0.184] | −3.298 [−5.487,−1.098] | +0.924 [−1.249,3.130] |
| Common | +0.049 [−2.621,2.482] | +3.081 [0.538,5.633] | −3.033 [−5.377,−0.856] |
| Adjusted rare−common | −2.487 [−5.382,0.664] | −6.413 [−9.849,−3.465] | +3.925 [0.802,6.805] |

Donor rare and common source-equal changes are −2.719 [−4.953,−0.377] and +2.970 [0.320,5.754]; net rare +1.553 [−1.750,4.247], net common −2.986 [−5.523,−0.775]. Net adjusted gap change is positive because the donor gap becomes more negative, not because rare coverage increases within the island. In particular, shared-frame restriction changes the comparison reference, not observed colonization or extinction. The northern broad n8 donor common change is instead −2.094 [−3.191,−0.980] (source −2.247 [−3.385,−1.206]), and the net common change is +2.014 [0.921,2.977] (source +1.539 [0.752,2.340]). No formal regional interaction yet. Northern literal-native n8 negative adjusted net also survives this diagnostic; both island and donor rare support increase (block +3.056 and +3.138). Origin scope is material. No literal-native generalization to the tropics.

## Limits

WCVP old snapshot 9472549694 not found, even in the original checkpoint: both WCVP panels explicitly nonestimable in the exact artifact. Do not silently substitute a new snapshot. Source archive expires 2026-12-07T13:31:06Z; no redistribution or archive extension authorized here. No independent dataset, causal filtering or within-lineage evolution established. Alternative donor definitions not run in these two jobs.
