# Same-island, same-genus-count validation — 2 December 2026

Source execution [island #379](https://github.com/zuizui0223/island/pull/379), [run 46810006361](https://github.com/zuizui0223/island/actions/runs/46810006361), [aggregate artifact 15570832645](https://github.com/zuizui0223/island/actions/runs/46810006361/artifacts/15570832645), commit cc68d75dd876d39011e9e4fe3f2eda93df03eb74. CI succeeded, both historical aggregate structures and all floating-point values replayed with absolute tolerance 1e-10. Downloaded single-member ZIP CRC valid; SHA256 matches job log: 7b448d7c11f9d8b405f021a0dc70799189a304f14c3c8641b7cdfd0fd1d738a5. Inner anonymous_identity_bridge.json SHA256 d030ef6bfcb3a59cf8ea9965138803a01eb2dd4abe6626a90eb289a3956b0f06. Original source artifact 10058653212 remained in island. No raw row or identity transfer.

## Prespecified primary and sensitivity results

Same 5 or 8 distinct genera and species on each side. U samples independently from both full recorded genus rosters; M uses identical uniformly drawn genus identities from their intersection. One species per selected genus. Both arms use the same fixed reference and exact-profile-k-adjusted rare-minus-common coverage. The effect is the conditional sampling-frame contrast M − U, not a causal removal or colonization effect. 40 draws; 399 reference null draws; 1999 conditional group bootstraps, separate block/source weights. Primary two-slot Holm uses the larger of the two one-sided null-centred bootstrap p values; both 95% intervals must be positive. Minimum 30 islands/10 blocks/10 source signatures. Numbers below are rounded from the authenticated aggregate.

| Scope | Region | n genera | parent / matched islands | blocks / sources | U (block) | M (block) | M−U (block, 95% CI) | M−U (source, 95% CI) | primary Holm |
|---|---|---:|---:|---:|---:|---:|---|---|---:|
| broad | North midlatitude | 5 | 736 / 733 | 50 / 63 | −0.008273 | −0.009009 | −0.000736 [−0.014976, 0.013030] | −0.001358 [−0.013887, 0.010832] | 0.5725 |
| broad | Tropical | 5 | 106 / 81 | 33 / 30 | −0.015548 | +0.005014 | +0.020562 [−0.002948, 0.042423] | +0.025391 [−0.003472, 0.049424] | 0.064 |
| broad | North midlatitude | 8 | 736 / 714 | 46 / 57 | −0.005559 | −0.013407 | −0.007848 [−0.023869, 0.008223] | −0.002791 [−0.015911, 0.010883] | sensitivity |
| broad | Tropical | 8 | 106 / 50 | 21 / 19 | −0.036576 | +0.009939 | +0.046514 [0.013000, 0.077982] | +0.049813 [0.011049, 0.090034] | sensitivity |
| literal source-native | North midlatitude | 5 | 67 / 67 | 16 / 23 | +0.022717 | −0.002520 | −0.025236 [−0.042676, −0.010377] | −0.025513 [−0.039385, −0.011881] | sensitivity |
| literal source-native | Tropical | 5 | 17 / 14 | 8 / 7 | — | — | nonestimable | nonestimable | sensitivity |
| literal source-native | North midlatitude | 8 | 67 / 66 | 15 / 22 | +0.004300 | −0.004377 | −0.008677 [−0.027003, 0.009890] | −0.018284 [−0.035262, −0.001340] | sensitivity |
| literal source-native | Tropical | 8 | 17 / 5 | 3 / 3 | — | — | nonestimable | nonestimable | sensitivity |

**Primary 0/2 passed.** Tropical five-genus point estimate and leave-one-group ranges positive, but both intervals include zero and Holm=.064. At eight genera the tropical sensitivity is positive under both groupings, raw and frequency-adjusted metrics (block raw +.046681 [.014652,.078192]; frequency-adjusted +.045508 [.010986,.077769]); these are correlated sensitivity endpoints, not independent replications or a replacement primary. North five/eight broad is unsupported and literal-native five reverses. Tropical native is below gate. No formal regional contrast was tested.

## Identification and next diagnostic

U versus M changes the marginal genus sampling frames, not just the correlation of genus identities across sides. For any additive difference of island and donor scores, drawing independent genus samples from the shared intersection has the same expected gap as jointly drawing identical genus labels from that intersection. Thus the result is a **shared-genus sampling-frame contrast**. It cannot identify causal effects of taxon turnover, extinction, historical filtering or pollinators. The stronger tropical n8 sensitivity may reflect the different selected islands, the number of genera sampled, or finite Monte Carlo error. Freeze a separate post-result diagnostic: compare n5/n8 within the exact n8 common-support cohort; estimate the island-side and donor-side changes separately; increase fixed draw count (1000) as numerical precision audit. Keep old primary and scope gates unchanged. Native WCVP and alternative donor analyses are not yet executed. No new general native-flora inference.

The original old n15/n10 metric was exact-profile-k-adjusted, whereas old same-5/8 metric was raw. Both are replayed on their historical definitions, not silently equated.
