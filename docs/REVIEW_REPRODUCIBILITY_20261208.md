# Article B | reproducibility and reviewer-access packet (8 December 2026)

> **Superseded journal-specific instructions (8 December 2026):** [active Ecological Research / IB2026 target](SUBMISSION_TARGET_ER_IB2026_20261208.md). The JBI requirements and proposed inquiry below are historical only; scientific, source-rights and access limitations remain relevant. No submission approval.

**Author-review only; not a data deposit.** Publication candidate pinned at `a2109130e932d61b374a8fe85820149171796fe8`. The [8 December Word/PDF build](https://github.com/zuizui0223/island-B/actions/runs/47978993002) succeeded; [archive](https://github.com/zuizui0223/island-B/actions/runs/47978993002/artifacts/16130414780), [page QA](https://github.com/zuizui0223/island-B/actions/runs/47978993002/artifacts/16131712653). Previous archives remain intact.

## Material inventory and checks

[Machine-readable inventory](../provenance/B_REVIEW_REPRODUCIBILITY_INVENTORY_20261208.json) enumerates 38 existing files by role, pinned commit and Git blob SHA-1. Includes manuscript/SI, five figures, their inputs and renderers, ten original evidence reports, source citations and recovery receipts. No underlying raw rows, no new cross-repository transfer, no licence clearance. This is an inventory, not a standalone raw-data or analysis archive.

[Verifier](../scripts/check_b_review_reproducibility_inventory_20261208.py) checks original blob and SHA-256 bytes, exact original SI table/source matches, added table row counts and S22/Fig5 equality, and byte-identical replay of all five SVGs. [Independent readback workflow](../.github/workflows/verify-joint-repertoire-review-readback.yml) checks the existing 8 December ZIP, outer digest, CRC, inner manifest, ten source files, original/additional SI tables, DOCX/PDF signatures and submission flags. Both produce machine-readable receipts; outcomes are not presumed in this design note. No new biological fit.

To run the source check from a review-tools checkout, supply a separate checkout at the pinned commit:
```sh
python scripts/check_b_review_reproducibility_inventory_20261208.py --source-root /path/to/pinned-source --output review_inventory_receipt.json
```

## Aggregate data dictionary

| Object | Meaning, units and caveats | Source |
|---|---|---|
| Marginal / joint Q | 1 − sum of squared category frequencies; mean over three separate axes vs observed triple categories | Main Methods; S1 |
| Profile and rarity | Ordered colour/form/symmetry triple; rare ≤2, common ≥26 species or genus carriers in fixed global reference; Hamming distance counts different axes | S2 |
| Coverage | Radius zero = exact; inclusive radius one = identical or one mismatch; neighborhood-only = radius one minus exact. Island minus donor, pp in figures. Absolute rare coverage and profile-count-adjusted rare-minus-common are distinct | Fig. 1; S2; v/lo/hi = point/conditional 95% cluster interval |
| M−U | Same five shared genera vs independent genus draws on identical cohorts; positive favors matching; primary 0/2 passed | Fig. 2; S3 |
| B,E,G,N,O | All recorded; exclude documented introduced; E restricted to documented-native genera; documented natives; opportunity null preserving genus-carrier strata. G−O is a reference-relative residual, not causal filtering | Fig. 3; S5–S6 |
| Envelope rows | Label, lower and upper fractions (×100 for plotted pp), negative/positive/unresolved subset counts; deterministic endpoint-specific bounds, not confidence intervals | Fig. 4 JSON; S8 |
| Prediction S22 / Fig. 5 | Region, eligible islands, common Brier gain, joint increment Brier, common log-loss gain, joint increment log loss, genus-equal joint increment Brier. Positive loss reductions favor added model. Known genus counts and equal predicted margins. No intervals in S22 | Fig. 5 CSV; S14 |
| Prediction S21 | Estimable panels /24 by scope; counts improving both proper composition scores; parentheses indicate both fixed-fold lower ranges positive; slope-error gain separately | S14; full 120+30 slots in island |
| Missing support | Nonestimable or gate-failed is not zero effect. Actual tropical support 15/8/9 vs 30/10/10; no new origin label | Fig. 4; S8 |

## Access gates and source recovery

The known [historical dispatch run 31666705636](https://github.com/zuizui0223/island/actions/runs/31666705636) has zero accessible artifacts in the run artifact-list API as checked on 8 December. Earlier ancestry audit reports HTTP 410 for old logs and unknown effective inputs. This checks a specific source, not proof no surviving copy exists. Do not rerun the old promotion or guess the final selected trait observation. Reopen only upon an authenticated new baseline, dispatch receipt or selected ledger.

Blocked components in the inventory remain under source-first custody. The full 150 panel rows, original biological inputs and protected computation are not bundled. The artifact and inventory cannot replace a lawful anonymous reviewer-access arrangement or a permanent archive of approved materials. No Dryad deposit, data release, permission or DOI.

[JBI instructions](https://onlinelibrary.wiley.com/page/journal/13652699/homepage/forauthors.html) also require double-anonymous review and a separate title page. Current author-review files and account-identifying repository links are **not anonymous submission files**. After access and author declarations are resolved, prepare neutral review links and separate title page, check identifying metadata and companion disclosure. See [close-out decision](SUBMISSION_CLOSEOUT_20261208.md). No author approval or submission.

## Current 10 December kit

The previous inventory and journal-specific instructions above are historical. The [current verified standalone kit](B_REVIEW_KIT_READBACK_20261210.md) includes all 24 numerical SI tables and the head sensitivity; [ER access decision](ER_REVIEW_ACCESS_DECISION_20261210.md) is the active author-approval proposal. Full prediction panels and biological reproduction remain blocked by exact source access and permissions.
