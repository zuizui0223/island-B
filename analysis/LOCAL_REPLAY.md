# Article B: authorized local empirical replay

The active research home is island-B. No island or FD checkout, automatic source download, or hosted-CI biological execution is needed by the following B-local entrypoints. Original source code and hashes remain preserved. This is a code migration, not an actual biological replay, data-release approval, or evidence of independence of underlying observations.

## Installation and synthetic verification

```sh
python -m pip install -r analysis/portable/requirements-replay.txt
python analysis/run_core_checks.py
python analysis/run_replay_checks.py
```

The extended dependencies follow the archived geographic workflow; some geographic package versions were not pinned historically and remain unpinned. The original Shapley and richness unit tests, native-status provenance helper hashes and historical matcher import path are retained. The old 57 workflows remain inert.

## Local execution only

The runner requires an explicitly authorized, pre-existing input directory outside the repository, and a fresh aggregate JSON output outside the repository and input root. It checks all five original input-file hashes before any non-prediction fit. The prediction scripts retain their original archive/nested-member/geography/configuration gates. It cannot run in GitHub Actions. No protected data, cohort keys or provider credentials should be copied into the repository.

```sh
python analysis/replay_b.py same-k --authorized-local-inputs \
  --input-root /private/original-source \
  --input old-richness=/private/reference/richness.json \
  --input old-shapley=/private/reference/shapley.json \
  --output /private/results/identity.json
```

The runner computes both historical richness and Shapley replays locally before the existing 1e-10 comparison gate. The original output remains intact if the gate fails. For rarity, provide the exact historic richness aggregate as `--input old=...`; the local replay is generated automatically.

| Task | Required named inputs (in addition to input root and output) |
|---|---|
| same-k | old-richness, old-shapley |
| rarity | old |
| alternative-donor, axis-neighborhood, axis-fixed-marginal, status-opportunity, native-opportunity | prior |
| native-frame | prior, native |
| membership-envelope | folder (GloNAF), poly, pdf, prior-glonaf, prior-sensitivity, prior-workload, prior-frame |
| atomic-concordance | v1, geometry, native |
| joint-prediction, common-or, stratified-or | analysis, ledger |

For prediction tasks, the supplied root contains the exact original geography/config paths and, for subsequent OR comparisons, the historical GATE2/COMMON_OR aggregate files at their original relative paths. They are data/receipt inputs, not a requirement to clone island. For membership-envelope, provide the authenticated historical geometry and source files; no network fetch or new source status is authorized. The optional WCVP input pair for native-opportunity is not included in the unified runner (the original CLI remains preserved).

The ten added source files are pinned in [REPLAY_DEPENDENCIES.json](portable/REPLAY_DEPENDENCIES.json). Synthetic and import checks test portability; they do not confirm a biological re-estimation. Original source rights, authorized access, complete 150-panel source artifacts, remaining external/acquisition dependencies and submission gates are unresolved. No new scientific results.
