# Article B analysis home

One repository, one manuscript. B owns rare floral-profile geometry, genus/status-frame analysis, exact membership envelopes and the general matched-marginal six-pair prediction. A retains its distinct isolation, reproductive and pollinator-side inference. Historical source archives remain immutable, not active publication routes.

- `legacy/scripts/`: all 71 original B-specific scripts, byte-identical.
- `legacy/workflow_recipes/`: all 57 original B-specific workflow recipes preserved as non-executable text; do not activate. Some recipes would download restricted input data.
- `portable/vendor/` and `portable/helpers/`: local numerical dependencies for the main rarity/identity/status-frame family, sourced from exact pinned same-owner code; no external repository checkout.
- `portable/prediction/`: local joint, common-OR and stratified-OR analysis scripts, shared parsing/roster functions only; the A-specific matched-recurrence inference is not included.
- `run_core_checks.py`: read-only original-source checks and synthetic fixture execution. No protected inputs or network-based data acquisition.

Run from this repository using Python 3.11:
```sh
python -m pip install -r analysis/portable/requirements.txt
python analysis/run_core_checks.py
```

The principal original rarity and status analysis entry points accept explicitly supplied local paths as in their frozen CLI. Set PYTHONPATH to analysis/portable/vendor:analysis/portable/helpers:analysis/legacy/scripts (absolute paths if running outside the repository). The prediction entry points require ISLAND_B_INPUT_ROOT pointing to authorized original geography/config and prior aggregate replay materials, and explicit --analysis, --ledger, --out paths. Original file digests and cohort gates remain in code. No raw data, protected artifact bytes, provider permission, or full biological replay transferred. Do not populate this repo with restricted inputs. Some historic acquisition, provenance and external-comparison scripts have additional legacy dependencies not yet ported; these are recorded as historical and must not be claimed runnable. No original fit has been rerun. Code-only migration is not a new licence declaration, submission or biological validation.
