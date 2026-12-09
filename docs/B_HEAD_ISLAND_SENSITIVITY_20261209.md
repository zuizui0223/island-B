# Article B — paired island–mainland head-coding sensitivity (9 December 2026)

## Scope and actual execution

Following the [reference-only counterfactual](B_HEAD_REFERENCE_SENSITIVITY_20261209.md), change the form code of the same 67 species (51 other_described, 16 tubular) to composite_head in a temporary analytical copy. This is a bounded, post-result coding sensitivity, **not an adjudicated correction**. Preserve the 2,234-species reference, all 928 original eligible islands, the original five donor lists and focal-name exclusion, the exact matched rosters, and equal sampling of 15 genera per side. The same 100 occupied profiles remain. Three conditions: frozen labels/bins; changed labels with frozen rare/common reference bins; changed labels with re-estimated bins using unchanged <=2 / >=26 thresholds. Both species-count and genus-count rarity and both exact (radius zero) and inclusive one-mismatch coverage are retained. Only the broad recorded-flora comparison is re-evaluated, not documented-native, same-genus prospective or visitor analyses.

The owner-only archive and all five required input member hashes were verified, together with the exact earlier private queue. The [original geometry aggregate](https://github.com/zuizui0223/island/actions/runs/46818813057/artifacts/15574436493) was independently downloaded: outer ZIP SHA256 4f3d7f8bd0555b631bb854c0865193fd4891227929d78eafa46224aabfd4ea2f; inner JSON SHA256 9cc4ef3bb751f4f8b6c918e8840602fa13f80aa019dd280e443174196aed163e. The dynamic-programming raw coverage calculation passed exhaustive synthetic checks. Uniform distinct-profile geometry correction uses the exact same hypergeometric formula and original two random seeds (20261206, 20261207), 1,000 draws per seed. Alternative scenarios share the exact same sampled genus/species indices within each side and seed. Paired changes use the same 1,999 cluster resamples per endpoint; cluster by spatial block and, separately, nearest GIFT donor signature. These are conditional cluster intervals, not independent replications or a new causal test.

The original strict all-endpoint 1e-10 numerical replay stopped at a tiny adjusted-score discrepancy; the diagnostic then evaluated all 144 estimate/interval sets against the archived aggregate. Raw coverage, rare-minus-common and their intervals (72 sets) agree exactly. Adjusted metrics (72 sets) differ by at most 7.546375806848082e-7 in proportion units (0.000075464 percentage points); maximum point-estimate discrepancy 2.2851911699733884e-7. The current environment Python 3.13.5 / NumPy 2.3.5 / pandas 2.2.3 differs from the archived recipe Python 3.11 / NumPy 2.4.6 / pandas 3.1.1. Exact source of the tiny numerical adjustment discrepancy was not isolated. After diagnosis, the separate verifier accepts raw differences <=1e-10 and adjusted differences <=1e-6, explicitly a **post-diagnosis numerical-equivalence criterion**, not a claim of bit-identical full replay or a preregistered gate. Actual data run and separate verifier passed that limited criterion. No frozen trait, source-quality field or historical primary result changed.

## Main sensitivity result

All 927 originally matched 15-genus pairs retained: tropical 106 islands / 42 blocks / 36 source signatures; northern midlatitude 742 / 52 / 65; southern extratropical 26 / 13 / 11; northern high latitude 53 / 7 / 3 (still unreportable under the original >=5 source-signature rule).

Genus-count rarity, radius-one adjusted rare-minus-common contrast, island minus donor, **percentage points**; bracketed numbers are conditional 95% cluster bootstrap intervals.

| Region | Cluster | Frozen | Head alternative, fixed bins | Head alternative, re-estimated bins |
|---|---|---:|---:|---:|
| Tropical | Spatial block | -3.594 [-4.986, -2.243] | -3.422 [-4.789, -2.068] | -3.568 [-4.982, -2.163] |
| Tropical | Source signature | -3.555 [-5.069, -1.981] | -3.357 [-4.873, -1.749] | -3.503 [-5.064, -1.865] |
| Northern midlatitude | Spatial block | -3.666 [-5.218, -2.184] | -3.513 [-4.982, -2.068] | -3.612 [-5.118, -2.170] |
| Northern midlatitude | Source signature | -2.931 [-4.296, -1.623] | -2.991 [-4.266, -1.739] | -3.132 [-4.429, -1.847] |
| Southern extratropical | Spatial block | -1.141 [-3.521, 1.069] | -0.522 [-2.733, 1.590] | -0.679 [-3.007, 1.515] |
| Southern extratropical | Source signature | -2.241 [-4.492, 0.022] | -1.639 [-3.685, 0.488] | -1.852 [-4.050, 0.386] |

Tropical and northern midlatitude radius-one relative deficits persist under both bin conditions, both rarity definitions and both clustering schemes. Southern extratropical point estimates attenuate toward zero and absolute-effect intervals still cross zero. This is not evidence of a uniform worldwide syndrome. At the central re-estimated genus-count endpoint, paired block-level change is +0.026 [-0.163, 0.206] pp for tropical and +0.054 [-0.199, 0.315] pp for northern midlatitude, compared with +0.462 [0.213, 0.740] pp for southern extratropical. The fixed-bin tropical paired change is small but positive (+0.172 [0.002, 0.347] pp); do not claim identical effects. Exact-match (radius-zero) contrasts are more sensitive, including a positive fixed-bin contrast in northern midlatitudes; the distinction between exact and neighborhood coverage remains necessary. None of these results validates the 67 alternate labels, the original source lineage, ecological function of a categorical mismatch, or any untested manuscript endpoint.

## Implementation and receipts

Actual executed diagnostic: [runner](../analysis/source_audit/diagnose_head_replay.py), SHA256 a09994a4e273e72ae347994dfb4f466a55a378535f28dd24ff5e8812840cd503. Actual executed verifier: [validator](../analysis/source_audit/validate_head_island_diagnostic.py), SHA256 d54fc2f1b6106ce39e2f367662fdaf3a31aa61a4bf88ccd0a0af00b756290212. Full local diagnostic JSON SHA256 0b5e11d34c40b4056fc8a758401a79c633b9a339f8d11dc3fbfd030e9c8d40da. Full compact verifier receipt SHA256 6950ea34684122886122f8f7543466b8501988c37526431e78cf249dff6edae9. The [committed aggregate](../evidence/B_HEAD_ISLAND_SENSITIVITY_AGGREGATE_20261209.json) is the exact derived rounded summary: SHA256 95b116c3bd50d1902be2d1f5a63c8eb868c3d8bce896d796528f5f16de3df83c, units percentage points rounded to six decimals; replay error/tolerance fields remain in proportion units. All twelve estimable definition-region adjusted contrasts, both cluster schemes, all three scenarios and paired changes retained. Raw and seed-level details are in the full local aggregate. No species, island, donor identifiers or counterfactual roster exported.

Replay locally only using the authorized original archive, private colour/form queue, and original aggregate ZIP. The diagnostic alone logs discrepancies; **the separate validation must pass before interpreting the results**.

```sh
OPENBLAS_NUM_THREADS=1 python analysis/source_audit/diagnose_head_replay.py \
 --archive /private/original.zip --queue /private/colour_form_no_pointer_private.json \
 --baseline /private/b-rarity-geometry-original-aggregate.zip --output /private/diagnostic.json
python analysis/source_audit/validate_head_island_diagnostic.py \
 --diagnostic /private/diagnostic.json --original /private/b-rarity-geometry-original-aggregate.zip \
 --output /private/verified_receipt.json
```

Keep the frozen manuscript estimates and source-access limitations. This bounded paired sensitivity is complete and should be incorporated as a supporting limitation/sensitivity rather than replacing original coding or reopening the full biological model suite. Human author review, original selected-source identity, source permissions and submission remain open.
