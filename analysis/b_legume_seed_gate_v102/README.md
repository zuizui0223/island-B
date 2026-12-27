# v102 result: the 1,000 km seed gate passes both checks
Rules committed before either test. GIFT run: GitHub Actions 52043348981 (public API, aggregates only; `GIFT.txt`). Phylogeny: local (`PHYLO.csv`).
- **A. Relatedness: passes.** Seed mass +0.53 [0.29, 0.76] per SD, 88 genera; Pagel's lambda estimated at 0. At lambda 1 +0.64 [0.41, 0.87]; Papilionoideae only +0.47 [0.18, 0.76].
- **B. GIFT floras: passes.** 152 tropical islands, 57 genera, 98 islands in 28 cells beyond 1,000 km: +0.60 [0.06, 1.15]. With the other traits +1.05 [0.40, 1.70].
- Where the change sits: cut at 500 km +0.01, 750 +0.28 (both unclear), 1,500 +1.08, 2,000 +1.17. Best-fitting cut among 14 tried: 1,250 km. "Somewhere past 1,000 km" is supported, an exact distance is not.
- Raw share of pool genera, <300 km to >2,000 km: sea-dispersed heavy 53 to 36%, sea-dispersed light 52 to 33% (3 genera), others heavy 29 to 0.9%, others light 38 to 4.7%.

## What did not hold
- Islands not in v101: +0.34 [-0.11, 0.78] (58 far islands, 24 genera): same direction, undecided. So this is a second data source for largely the same islands, not a new set of islands.
- Pacific alone +0.25 [-0.27, 0.76], undecided; without the Pacific +0.72 [0.03, 1.42].
- Naturalized genera are **not** lighter-seeded in GIFT (+0.20 [-0.23, 0.62]; joint -0.13 [-0.62, 0.35]); the v101 hint is not replicated. In the joint model they are taller (+0.66) and more often nodulating (+0.40), uncorrected.
- Nodulation of native genera: +0.14 [-0.22, 0.49]. Sea dispersal by itself: +0.26 [-0.03, 0.56].
Limits: genus level; only genera with complete traits; seed mass and sea dispersal are entangled; cross-sectional; nothing on life after arrival.
