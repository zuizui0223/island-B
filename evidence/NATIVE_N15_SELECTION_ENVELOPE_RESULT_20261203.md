# Unchanged-native n15 cohort selection envelope — completed 3 December 2026

Protocol frozen in B commit 5e9c0a32508a32f048b8d4a3bc10268676a29717 before the independent local computation. Original owner-only archive restored, 105740636 bytes, SHA256 b7d7f357d9d4d93062abc4671f27434725f6e0da07c48c1c574c2b601c64f999, CRC of all 364 members verified, all five original member hashes checked. Original 928 islands, 2234 complete species, 100 profiles, rare species-count 29 / genus-count 37 profiles reproduced. Original n15 36 tropical islands (14 blocks, 13 first sources), with 17 originally >=50% resolved (8 blocks, 9 first sources); 82 northern midlatitude native-eligible and 68 originally >=50% resolved (14 blocks, 20 first sources). Independent Python dynamic-programming implementation reproduced all 48 prespecified prior point estimates to maximum absolute difference 3.469446951953614e-18; toy expected coverage matched exhaustive combinations. Code SHA256 b478b3a4df80c7b2b1b1b2081eabee47fe6b42d68bb6404e05336cb4da4fba80, identical repository Git blob 037d489ada15aa669cb434feb78eee0a668fed1e at [source commit 37a3825](https://github.com/zuizui0223/island/blob/37a3825bd20c8a126be5899b034178c865f9c0de/scripts/run_island_b_native_n15_selection_envelope.py). Anonymous complete JSON 96,640 bytes, SHA256 095732621fa946c29aa880af2ed7a0ac8e8d91c9120c6b3eb90b47f1d0acfc5f, generated offline; no private keys or row-level data exported.

## Deterministic enumeration, not a new confirmatory test

All subsets retaining the original 17 resolved islands, containing 30–36 of the 36 original native-eligible tropical islands, with >=10 geographic blocks and >=10 first-donor groups, were enumerated. All group weights are recomputed within each subset. No new origin status or source candidate was used. Keep the documented native and all-recorded rosters, original donors (focal all-recorded names excluded), n15 distinct genera and one species per genus, and all original rare bins unchanged.

| Subset size | Possible | Group-support-feasible |
|---:|---:|---:|
| 30 | 27132 | 27011 |
| 31 | 11628 | 11612 |
| 32 | 3876 | 3875 |
| 33 | 969 | 969 |
| 34 | 171 | 171 |
| 35 | 19 | 19 |
| 36 | 1 | 1 |
| Total | 43796 | 43658 |

All ranges below are **percentage points of point estimates**, not confidence intervals. N = original documented native island-minus-donor; N−B = paired native-minus-all-recorded contrast (same donor cancels). Exact = exact rare profiles; neighbor = one-axis neighbor-only increment above exact coverage. Every range uses all 43,658 admissible mathematical subsets, not actual validated status completions.

| Rarity | Metric | Tropical only, block | Tropical only, source | Tropical−north resolved50, block | Tropical−north resolved50, source | Tropical−north all eligible, block | Tropical−north all eligible, source |
|---|---|---:|---:|---:|---:|---:|---:|
| Species | N exact | −0.8289 to −0.0622 | −0.5318 to +0.0058 | −1.1261 to −0.3595 | −0.9027 to −0.3651 | −1.3276 to −0.5609 | −0.8250 to −0.2874 |
| Species | N neighbor | −4.5763 to −1.4400 | −4.7901 to −2.6986 | −6.2396 to −3.1033 | −6.4114 to −4.3200 | −5.3349 to −2.1986 | −5.6725 to −3.5811 |
| Species | N−B exact | −0.1302 to +0.4189 | +0.0235 to +0.4695 | −0.1382 to +0.4109 | +0.0167 to +0.4627 | −0.3666 to +0.1825 | −0.0039 to +0.4422 |
| Species | N−B neighbor | −2.0578 to −0.5293 | −2.1446 to −1.0073 | −3.7619 to −2.2335 | −3.5608 to −2.4235 | −3.8518 to −2.3233 | −3.5135 to −2.3762 |
| Genera | N exact | −0.4600 to +0.1286 | −0.2756 to +0.1100 | −0.8293 to −0.2408 | −0.7441 to −0.3585 | −1.0343 to −0.4457 | −0.6224 to −0.2368 |
| Genera | N neighbor | −5.6860 to −2.1239 | −5.6943 to −3.2589 | −6.7687 to −3.2066 | −7.1477 to −4.7123 | −5.5202 to −1.9580 | −6.2668 to −3.8314 |
| Genera | N−B exact | −0.3401 to +0.2466 | −0.2875 to +0.1527 | −0.2402 to +0.3464 | −0.2808 to +0.1595 | −0.4748 to +0.1119 | −0.2615 to +0.1788 |
| Genera | N−B neighbor | −2.1695 to −0.5012 | −2.1753 to −0.9977 | −3.6846 to −2.0163 | −3.4657 to −2.2881 | −3.4751 to −1.8068 | −3.1115 to −1.9339 |

All 43,658 values negative for the rare neighbor-only N and N−B endpoints under both rarity definitions, both groupings, and all three comparison scopes. N exact regional contrast is also negative in all subsets; tropical-only exact is not uniformly negative, and paired N−B exact regional contrasts are not consistently negative across definitions/groupings. No selective promotion of exact results. This establishes a deterministic direction-stability result for the unchanged documented-native roster conditional on achieving the original support gate by adding eligible islands and retaining the original 17. It does NOT establish that any hypothetical selection can actually be resolved, that the native labels are correct, a significance claim, independence of the many overlapping subsets, or native ecological assembly causation. In particular, a change of native roster, removal of disputed old labels, or loss of the original 17 islands falls outside this envelope. Original primary remains failed and original literal status unchanged. Candidate-assisted bootstrap and disputed-native removal are separate diagnostics.

## Execution problems and next boundary

Source-assisted CI 47000775375 failed on missing historical matcher in current regular Python package; c7e1518 verifies the historical matcher blob and identical _text helper before adding its package directory. Its preflight run 47001844495 then failed because PyMuPDF was installed after the import test. a91af5b moves the same pinned dependency before import preflight. [Corrected run 47002316812](https://github.com/zuizui0223/island/actions/runs/47002316812) reached computation after successful preflight, source acquisition and prior aggregate authentication. Corrected run completed successfully. See [source-assisted result](SOURCE_ASSISTED_RESOLUTION_SENSITIVITY_RESULT_20261203.md); conditional broad union passes support with original native roster, while disputed-origin exclusion does not. The independent envelope result above is complete and distinct.
