# v105: do plants that use the same partners share islands? Above-ground and below-ground neighbours (written before any co-occurrence was computed)
Seen beforehand: support counts only (34 legume genera with recorded rhizobia, 561 pairs, 422 sharing at least one rhizobial genus).
Idea: a legume cannot carry its pollinator or bacteria to an island, but may find them there if other plants already keep them. If so, genera sharing partners should occur together more than their own distributions and dispersal explain.
- Islands: 564 tropical islands of v101. Genera on >=10 islands. An island counts for a genus only if the genus is in its source pool.
- Baseline: each genus's presence from log distance (and square), log area, log native richness, four climate axes (ridge logistic). Pearson residuals, minus the island mean over genera. Association of a pair = mean product of residuals over islands where both could occur (>=50), Fisher-scaled correlation.
- **P1 below ground**: legume pairs; similarity of recorded rhizobial genera (Jaccard; Andrews & Andrews 2017, doi 10.3390/ijms18040705, plus Bamba et al. 2016 for Canavalia and Vigna).
- **P2 above ground**: legume x animal-pollinated non-legume genera; same flower symmetry and same main colour (0, 1 or 2 matches). Genus symmetry >=90%, main colour >=60% of recorded species.
- Held in both: genus effects, difference in seed mass, in height and in woodiness; in P1 also difference in sea-dispersal share and phylogenetic distance (matK tree; pairs without a tip are given the mean and flagged).
- Test: slope on standardized similarity, P from 1,999 permutations of genus labels of the similarity residuals. Predicted sign positive. Holm over P1 and P2, .05 (two-sided P).
- **Method check**: similarity in seed mass should bind genera (v101, v102). If it does not, the method is not reading what decides island membership.
- Planned: P1 and P2 on islands <=300 km and >300 km separately; the effect should be stronger far away, where partners are scarcer. P1 with any shared genus other than Bradyrhizobium, which is nearly everywhere.
Reading: a positive result agrees with partner sharing but does not prove it; shared habitat (for example beaches) can do the same. Rhizobia are recorded at genus level, mostly outside these islands.
