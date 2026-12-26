# v63 stage 1 status: flower length fails, plant traits await the data file

`PROTOCOL.md` was written before any count; it and the first count are committed together.

- **Flower length (NHM ADEPT, corolla tube): fails.** 1,771 species with a numeric length. Median coverage of native island species 6.6% in northern midlatitudes and 3.3% in the tropics; no usable island in either (`FLOWER_COVERAGE.csv`). Set F3 therefore fails too, whatever the plant traits show.
- **Plant traits (S2, S4): not counted yet.** The Diaz et al. 2022 table is not reachable from the analysis environment. The reader was tested on a synthetic file only.

```sh
python coverage.py --native native.pkl --geography corrected_geography_covariates.csv --islands island_metrics.csv --diaz SPECIES_MEAN_TRAITS.xlsx --output PLANT_COVERAGE.csv
```
`native.pkl` comes from `analysis/b_legume_nodulation_v59/native.py`.
