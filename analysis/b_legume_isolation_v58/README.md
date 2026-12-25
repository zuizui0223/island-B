# v58: legumes and bilateral flowers along island isolation (exploratory)

Post-result and exploratory: legumes were chosen after v56/v57 pointed to them. No manuscript change, and no change to the failed v52-v57 gates.

## Question
Does the legume share of island floras fall with isolation, and does the share of bilaterally symmetric flowers fall with it?

## Data
All inputs are already public in `zuizui0223/island` (main):

- `data/v2/staging/gbif/collected/island_species_occurrences.csv.gz` (GBIF names, **native and introduced mixed**, taxonomy unresolved)
- `data/v2/external/traits/wang_2023_symmetry/wang_2023_species_symmetry_snapshot.csv.gz` (family and symmetry)
- `results/geography_20260924/corrected_geography_covariates.csv`
- `results/floral_space_20261106/direct/island_metrics.csv` (region, block, area)

Family comes from an exact genus match (about 85% of species; unmatched names include ferns, but also Rosaceae and *Ficus*). Symmetry uses the species value, else a genus with one unanimous value.

Wind-pollinated groups are removed before the flower outcomes, using the family and genus lists in `run.py`. This matters: Poaceae supplied about 25% of all records coded bilateral.

## Model
Island-level percentage, OLS, equal island weight. Predictor: 1 SD of log10(distance to continent + 1). Adjusted for log area, log recorded richness, four climate axes and region. 95% intervals clustered by spatial block. At least 30 scored animal-group species per island.

## Results (percentage points per SD of isolation)
| Outcome, pooled | 30+ species (2,411 islands) | 100+ species (1,605 islands) |
|---|---:|---:|
| Legumes, all plants | -0.44 [-0.70, -0.18] | -0.44 [-0.72, -0.16] |
| Legumes, wind groups removed | -0.52 [-0.84, -0.20] | -0.49 [-0.82, -0.16] |
| Bilateral flowers, wind groups removed | -0.61 [-1.39, 0.16] | -0.19 [-1.02, 0.63] |
| ... contributed by legumes | -0.35 [-0.68, -0.02] | -0.32 [-0.68, 0.03] |
| ... contributed by other families | -0.27 [-0.97, 0.44] | +0.13 [-0.65, 0.91] |

Regional estimates are in `results/`.

- The legume decline is negative in all four regions; the tropical interval includes zero.
- Bilateral flowers: near zero in northern midlatitudes; lower with isolation at northern high latitudes (30+ species) and in the southern extratropics (100+ species); uncertain in the tropics.
- **Replacement of legumes by other bilateral families is not shown.** An interval that includes zero is not evidence that the share is maintained. An earlier calculation that seemed to show a stable share still contained grasses.
- No test of rhizobia, dispersal or pollinators.

## Next: native species only
Run owner-local with the private status table. It needs `island_id`, `accepted_species` and `origin_status` (rows equal to `native` are kept; change the column with `--status-column`):

```sh
python analysis/b_legume_isolation_v58/run.py \
  --occurrence island_species_occurrences.csv.gz \
  --symmetry wang_2023_species_symmetry_snapshot.csv.gz \
  --geography corrected_geography_covariates.csv \
  --islands island_metrics.csv \
  --status PRIVATE_status_flora.csv.gz \
  --output NATIVE.csv
```

Reading rule, fixed before the native run, using the pooled 30+ species rows:

1. `legume_all`: upper limit below 0 = decline holds in recorded natives. Otherwise stop the legume story.
2. `bilateral`: interval wholly within +/-1 point = share maintained; upper limit below 0 = share falls; otherwise unresolved.

Omit `--status` to reproduce `results/ALL_RECORDS.csv`; add `--min-species 100` for the second file. Only regional aggregates are written.
