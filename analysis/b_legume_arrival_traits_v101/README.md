# v101 result: beyond about 1,000 km, heavy-seeded legume genera hold on in the tropics while light-seeded ones drop out (exploratory)
88 genera, 564 tropical islands (15 with no native legume), explicit continental pool. Genus on island, logistic model, errors clustered by genus and spatial block.

## Pre-set test (steady change with log distance)
- Tropics: sea +0.07 [-0.10, 0.24], seed +0.07 [-0.04, 0.17], height -0.03 [-0.14, 0.09], nodulation +0.04 [-0.06, 0.14]: not supported.
- Functional isolation passes Holm (.047) but **against the prediction**: +0.13 [0.03, 0.22]. Genera without a close functional neighbour are not lost first. Not robust: joint model +0.05 [-0.04, 0.14]; trait permutation P = .12.
- Cancellation, as defined (negative seed effect once sea is held): not supported.
- North: none after Holm (height .059).

## Post hoc (`posthoc.py`, written after seeing that change sits beyond 1,000 km)
- **Seed mass, beyond 1,000 km against nearer: +0.45 [0.22, 0.69] log-odds per SD**; trait permutation P < .001; joint with the other traits +0.62 [0.34, 0.89]; without the Pacific +0.34 [0.05, 0.62] (104 far islands, 16 blocks); nearest pool only +0.34 [0.07, 0.60]. Cut at 500 km +0.15 (unclear), 750 +0.24, 1,500 +0.46, 2,000 +0.70.
- Share of pool genera present, <300 km to >2,000 km (raw): sea-dispersed heavy 18 to 24%, sea-dispersed light 27 to 17%, others heavy 12 to 0.3%, others light 23 to 3%. Only 5 and 15 genera in the sea-dispersed cells. So heavy seeds persist with sea dispersal; among other genera alone the seed effect is unclear (+0.32 [-0.11, 0.75]).
- Sea dispersal itself: Jin share +0.13 [-0.11, 0.38]; drift-genus list +0.26 [0.07, 0.46].
- Nodulation: -0.03 [-0.29, 0.22].
- Introduced genera, joint model: seed -0.42 [-0.79, -0.06], height +0.46 [0.09, 0.83]; singly neither is clear.
Limits: the 1,000 km cut was suggested by v93 and by this data set, so an independent test is needed; related genera are not independent (no phylogeny); regional status; no measure of pollination or growth.
