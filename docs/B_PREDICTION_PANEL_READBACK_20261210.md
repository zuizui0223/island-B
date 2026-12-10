# Article B — original 150-panel prediction aggregate readback (10 December 2026)

## Completed verification, not a new fit

The outstanding Table S21 source-level check is now completed. In the original island source custody, [run 47774068840 / artifact 16038274549](https://github.com/zuizui0223/island/actions/runs/47774068840/artifacts/16038274549) retains the separate author-only prediction companion. The actual downloaded 223,955-byte outer ZIP matches its reported SHA256 8f3bd4e30c1401b2372e719454c3257d095120957603f2e3639b3a380fea3ad2. The 223,848-byte inner ZIP has SHA256 c8a96396cfe8b6a3df6ebe70511911b4e4a5a6578b00c6ef3a9c7194c764a226. Both pass CRC; exact inner roster, all four manifest-member sizes/hashes, and both originally recorded table hashes pass. The companion declares cross-repository release unapproved. No source panel CSV or underlying biological rows have been transferred to B or a new public artifact.

The [executed owner-local verifier](../analysis/source_audit/verify_b_prediction_panels_20261210.py), SHA256 f7f28b416ec776623a48b2aaa9d288982db14349610b9fd1ad8f0217f873a6a5, independently authenticates the previously verified B standalone kit, including its 304 manifest files and exact SI Git blob. It reads the two original panel CSVs, not the S21 summaries, and reconstructs the S21 and S22 numerical rows from their recorded fitted fields. This is independent aggregate readback/recalculation from existing results, not independent biological data, a new estimation, or a grant of reviewer access. The actual receipt [JSON](../provenance/B_PREDICTION_PANEL_READBACK_20261210.json) has SHA256 3657983c104c4a89c5aced357d4f13121749bed235b1add51d2193ee1ad79cb9.

## Full panel accounting

| Source family | Planned slots | Fitted | Insufficient target support |
|---|---:|---:|---:|
| Internal six pairs × four regions × five scopes | 120 | 83 | 37 |
| External two pairs × three regions × five scopes | 30 | 5 | 25 |
| Total | 150 | 88 | 62 |

All keys unique and planned slots present. For both tables, the recorded status agrees with the >=50 eligible target, >=10 block and complete scoring gate; fitted output fields present, nonestimable output fields blank. The internal pooled/matched/stratified comparator algebra passes 3,735 checks of two gain components summing to the total and island-equal means reproducing gain components (maximum absolute arithmetic error 4.34e-15). The original pooled comparator total equals the recorded original gain for every fitted panel/metric. This verifies arithmetic and support fields, not the original holdout species embargo or the historical model fits themselves.

| S21 scope | Fit | Common vs independence | Genus joint vs common | Genus joint vs independence | Slope improved |
|---|---:|---:|---:|---:|---:|
| Exact atomic Direct | 19/24 | 10 (8) | 16 (13) | 13 (10) | 10 |
| Axis-level Direct | 19/24 | 10 (8) | 16 (12) | 11 (9) | 9 |
| High only | 18/24 | 7 (7) | 11 (7) | 10 (8) | 11 |
| Literal native | 10/24 | 6 (4) | 6 (3) | 6 (3) | 5 |
| Exact atomic Direct, ≥30 | 17/24 | 10 (9) | 14 (11) | 11 (9) | 9 |

Counts use positive gains in both proper scores, parentheses require both fixed-fold lower ranges positive. Slope gains use the absolute association-slope error comparison against matched independence. All five S21 rows exactly match the current SI and standalone kit CSV. All four S22 colour-symmetry rows exactly match the current SI, kit CSV and Figure 5 source CSV at the reported five-decimal precision. The numerical table verification coverage is now 24/24 across the existing kit and this additional owner-local receipt; the older standalone kit alone still has only 23 direct source-table checks.

The main strict Direct claims also reproduce: original joint-vs-independence both-score gains 13/19 (both lower ranges positive 10/19), original slope gain 9/19; matched joint-vs-common 16/19, falling to 11/19 under genus-equal weighting, matched slope gain 10/19. Pooled OR accounts for 78.7–97.6% of the original colour-symmetry Brier gain; stratified common vs pooled improves both scores in 4/19. Colour-symmetry gains in all four original regions, genus-equal Brier increment negative in three, and matched joint slope sign wrong in three. External primary only one of six slots fit (71 northern entities /35 blocks, reported .00663/.01910 and genus-equal Brier -.00154 all match); n5 northern 106 and tropical 56 entities both have positive proper-score gains. Full external nested field semantics, exact original biological input access/rights and refit remain unverified.

## Disposition

No new scientific fit, new labels, manuscript/figure changes, original source identity or licence certification, reviewer invitation, cross-repository full-panel release, or submission. The S21 aggregate verification blocker is closed, not the underlying access blocker. Preserve the existing formatted manuscript and kit; distribute this additional receipt only as authorized. The original companion remains under island custody. Keep 120+30 full panels, including 62 nonestimable slots, available in an approved durable access arrangement; do not replace them with positive-only summaries.

Replay locally, not hosted CI, using the authorized exact outer source companion and the original verified standalone B kit:

```sh
python analysis/source_audit/verify_b_prediction_panels_20261210.py \
  --companion /authorized/island-source/prediction-companion.zip \
  --kit /authorized/B_AUTHOR_REVIEW_REPRODUCIBILITY_KIT.zip \
  --output /private/prediction-panel-readback.json
```

The verifier requires the exact original bytes of both ZIPs and writes only aggregate counts, digests and verification flags. The present source-access and author-approval plan remains active.
