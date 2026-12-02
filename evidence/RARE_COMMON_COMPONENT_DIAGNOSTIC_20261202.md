# Rare versus common coverage: diagnostic after the same-k bridge

Source: [run 46810006361](https://github.com/zuizui0223/island/actions/runs/46810006361), aggregate 15570832645. Downloaded ZIP SHA256 verified against GitHub metadata (7b448d7c11f9d8b405f021a0dc70799189a304f14c3c8641b7cdfd0fd1d738a5); CRC valid. Historical replay succeeded. This note does not replace the failed two-slot primary family.

The raw gap is rare coverage minus common coverage. For the paired frame contrast M−U, the raw gap change equals the rare-coverage change minus the common-coverage change. The profile-count-adjusted gap has an additional reference-geometry term. The component estimates below are already present in the authenticated anonymous aggregate; this is a post-result reading, not a new fit.

| Scope / region / genera | Rare change, block [95%] | Common change, block [95%] | Raw gap change, block | Rare change, source [95%] | Common change, source [95%] |
|---|---:|---:|---:|---:|---:|
| Broad tropical 5 | −.003478 [−.019189,.010599] | −.023087 [−.044161,−.001128] | +.019609 | +.001735 [−.015332,.018286] | −.023332 [−.047090,.002647] |
| Broad tropical 8 | +.010222 [−.012808,.032379] | −.036460 [−.058081,−.014112] | +.046681 | +.015921 [−.015636,.044548] | −.033963 [−.060217,−.009374] |
| Broad northern 5 | +.009912 [−.002883,.023492] | +.012988 [.001241,.024497] | −.003077 | +.004237 [−.004833,.013155] | +.006821 [−.002632,.015493] |
| Broad northern 8 | +.009775 [−.003836,.023667] | +.018791 [.008845,.028654] | −.009016 | +.011053 [−.002822,.023964] | +.014641 [.005020,.023796] |
| Literal native northern 5 | +.003768 [−.008830,.016939] | +.031300 [.010855,.051850] | −.027533 | +.001747 [−.010366,.015019] | +.028978 [.014314,.044828] |
| Literal native northern 8 | +.010480 [.000355,.021883] | +.020372 [.002893,.037401] | −.009892 | +.003802 [−.010039,.017319] | +.022942 [.010060,.034732] |

Tropical n8 raw change is driven in point estimate mainly by reduced common coverage relative to source (−.03646), not demonstrated restoration of rare coverage (+.01022, both intervals span zero). North broad n8 common coverage changes in the opposite direction; the literal-native northern n5 negative gap shift likewise reflects a positive common component. These component intervals are descriptive, not a newly corrected hypothesis family; no formal regional contrast has been established. The relative rarity gap must not be interpreted as absolute rare-profile loss or recovery.

## Frozen follow-up diagnostic (post-primary, not rescue)

1. On exactly the same n8-eligible island/source pairs, evaluate both n5 and n8. Separate the effect of sampling size from changing eligibility; keep the original full n5 cohort as a separately labelled comparison.
2. For each roster and sampling frame, calculate expected raw rare/common coverage analytically. For a reference profile, let q_g be the fraction of genus g's species outside its radius-one Hamming neighbourhood. For uniform sampling of n distinct genera and one species per genus, noncoverage is the mean product of q_g over all n-subsets. Compute the normalized elementary symmetric polynomial by stable dynamic programming. Validate against exhaustive synthetic enumeration. This removes the 40-draw Monte Carlo noise for raw endpoints. For the profile-count-adjusted endpoint, retain the original 399-draw reference table and use two fixed 1000-draw estimates of expected reference gap conditional on the sampled distinct-profile count. Report numerical seed agreement, not independent biological replication.
3. Partition M−U into island-side frame shift minus donor-side frame shift, separately for rare, common and adjusted gap. U and M differ in marginal genus sampling frames; the joint matching correlation is not itself identified by the difference of means. Report conditional block/source intervals and paired n8−n5 changes. No claim of causal genus loss, colonization or adaptation.
4. Repeat on the original WCVP regional-compatible roster, using the archived WCVP/TDWG inputs and historical no-introduced-promotion rule. Preserve >=30 carriers, >=30 islands, >=10 blocks, >=10 first sources and fixed n5/n8. WCVP compatibility is not literal island nativeness. If support fails, report nonestimable. Alternative donor definitions remain a later separate sensitivity.

All work executes inside the original island source custody; only anonymous aggregates leave the source runner. No change to the original primary gate or Article A/FD allocation.

## Execution and source availability

Initial diagnostic [run 46811180218](https://github.com/zuizui0223/island/actions/runs/46811180218) passed synthetic and native-status tests but stopped before opening source inputs: archived WCVP artifact 9472549694 returned HTTP 404 and the original run no longer lists it. The original 928-island checkpoint 10058653212 remains available (GitHub metadata expiry 2026-12-07T13:31:06Z). No newer WCVP ledger is substituted. Revised commit a076dcec63887bebe3bcc947eb5c723e0a4a3e62 continues broad and literal-native panels, attempts the exact SHA-pinned WCVP bytes only if present in the original checkpoint, otherwise explicitly records the WCVP scope as nonestimable. [Revised run 46811366662](https://github.com/zuizui0223/island/actions/runs/46811366662) is in progress. The separate [nested-frame Monte Carlo diagnostic 46811235311](https://github.com/zuizui0223/island/actions/runs/46811235311) is complementary numerical validation, not an independent biological replicate. No new result asserted before the aggregate is read. Archive retention is an urgent reproducibility issue; any long-term source retention must remain in authorized source custody, not the public Article B repository.
