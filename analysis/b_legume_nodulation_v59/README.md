# v59: do native legumes thin out with isolation, and is nodulation the reason? (exploratory)

No manuscript change. Island-level aggregates only.

## Native status
Public WCVP (rWCVPdata 0.8.0, commit c0c0be70) matched to GBIF names; 94% of species matched. A record is native when the accepted species is native, extant and not doubtful in the island's WGSRPD level-3 area (nearest area, at most 1 degree away). This is **regional** native status, not island-level status: 72% of records native, 12% introduced, 16% unresolved. The private status table has not been used.

## 1. Native decline
The v58 reading rule, fixed before any native run, applied with unchanged v58 code (`results/V58_RULE_NATIVE_WCVP.csv`):

- `legume_all`, pooled: -0.42 points per SD of isolation [-0.75, -0.08]. **Rule 1 met.**
- `bilateral`, pooled: -0.39 [-1.35, 0.56]. **Rule 2 unresolved.**

With WCVP families and all native angiosperms and ferns as the denominator (50+ species, `results/RESULTS.csv`): pooled -0.48 [-0.82, -0.14]; tropics -1.21 [-1.99, -0.44]; southern extratropics -1.68 [-2.22, -1.14]; northern high latitudes -0.67 [-0.95, -0.40]; northern midlatitudes -0.14 [-0.49, 0.21].

## 2. Nodulation contrast (tropics)
Prediction of the rhizobia hypothesis: non-nodulating legumes should make up a **larger** share of legumes on remote islands.

Genus classes were written before the estimates, from subfamily membership and the losses reported in Tedersoo et al. 2018 (doi:10.1111/jvs.12627). They are hand-coded, not the Afkhami et al. 2018 table. Ambiguous genera are excluded. An earlier provisional contrast on all records (native and introduced) had already been seen.

| Test | Log-odds per SD | 95% interval |
|---|---:|---:|
| **Primary:** non-nodulating share within legumes | -0.085 | [-0.233, 0.063] |
| 10+ legumes | -0.136 | [-0.298, 0.026] |
| Sea-drifted genera removed | -0.217 | [-0.430, -0.005] |
| *Senna* removed | -0.023 | [-0.215, 0.168] |
| Nodulating legumes in flora | -0.144 | [-0.248, -0.039] |
| Non-nodulating legumes in flora | -0.244 | [-0.412, -0.075] |

**Not supported.** Both groups decline, and every within-legume estimate in this table has the opposite sign to the prediction. Correction from the v62 audit: on islands beyond 100 km the sign reverses (+0.071 [-0.059, 0.202]), and seven misclassified genera were corrected with little effect (-0.087 [-0.235, 0.062]). This does not show that rhizobia are irrelevant: soils were not measured, and nodulation follows phylogeny.

## 3. Sea dispersal (follow-up made after seeing section 2)
The sea-drifted genus list was in the code before section 2 was run, as a sensitivity. Testing it as an explanation is post-result, and the list is hand-coded at genus level.

| Tropics | Log-odds per SD | 95% interval |
|---|---:|---:|
| Sea-drifted share within legumes | +0.395 | [0.186, 0.605] |
| Sea-drifted legumes in flora | +0.131 | [-0.010, 0.272] |
| Other legumes in flora | -0.273 | [-0.405, -0.140] |

Working reading: legumes able to cross the sea persist, the others drop out. It needs a published seed-dispersal source, at species level, chosen without looking at island occurrence.

## Replay
```sh
python native.py --wcvp rWCVPdata --wgsrpd wgsrpd --occurrence island_species_occurrences.csv --islands island_metrics.csv --pickle native.pkl --status status.csv
python run.py --native native.pkl --geography corrected_geography_covariates.csv --islands island_metrics.csv --output results/RESULTS.csv
```
