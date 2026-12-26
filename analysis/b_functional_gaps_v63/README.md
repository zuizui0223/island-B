# v63 stage 1 result: plant traits pass in the north only; flower length fails

`PROTOCOL.md` was written before any count; it and the first count are committed together.

- **Flower length (NHM ADEPT, corolla tube): fails.** 1,771 species with a numeric length. Median coverage of native island species 6.6% in northern midlatitudes and 3.3% in the tropics; no usable island in either (`FLOWER_COVERAGE.csv`). Set F3 therefore fails too, whatever the plant traits show.
- **Plant traits: pass in northern midlatitudes, fail in the tropics** (`PLANT_COVERAGE.csv`). S4 is therefore primary, northern midlatitudes only.

| Set | Region | Usable islands | Blocks | Median coverage | Nearest / farthest quarter | Gate |
|---|---|---:|---:|---:|---:|---|
| S4 | northern midlatitude | 608 | 22 | 44.8% | 68.8% / 30.1% | pass |
| S2 | northern midlatitude | 862 | 40 | 66.7% | 80.5% / 50.5% | pass |
| S4 | tropical | 0 | 0 | 6.7% | 8.8% / 4.5% | fail |
| S2 | tropical | 0 | 0 | 19.2% | 21.8% / 12.4% | fail |

- **Coverage is not balanced.** The near-to-far ratio is 2.3 for S4 and 1.6 for S2, above the 1.25 limit, so stage 2 must equalise coverage before measuring any gap. S4 clears the 20-block minimum narrowly.

Trait file: `Species_mean_traits.xlsx`, CC-BY 4.0, doi:10.17871/TRY.81. The TRY site was redirecting to a disabled page on 2026-12-26, so the copy in github.com/kydahl/biodiv-hotspots (commit 1f9a7a00) was used; SHA256 bd43ffb1543fe2a3d282e4b7c6b0daa8241dae56d7ea3330671f2c26656d557d. Its species count (46,047) and the four trait counts equal those in the data paper. Compare with the TRY original when the site returns.

```sh
python coverage.py --native native.pkl --geography corrected_geography_covariates.csv --islands island_metrics.csv --diaz SPECIES_MEAN_TRAITS.xlsx --output PLANT_COVERAGE.csv
```
`native.pkl` comes from `analysis/b_legume_nodulation_v59/native.py`.
