# v116: the mutualism filter in two steps
Extends Delavaux et al. 2024 (10.1038/s41586-024-07110-y) on their public data (IslandLDG commit 7edb40f): the same 212 oceanic islands, grouped by archipelago and compared with the three nearest continental regions instead of a latitude curve. Protocol committed before results. Two code errors were corrected after the freeze and before any result was seen: a column-name clash, and gymnosperm families left in the continental pool.

| Primary test (log odds) | Animal pollination | AM fungi | N fixation |
|---|---|---|---|
| Arrival: arrived v continent | **-2.06 [-2.39, -1.74]** | **-0.55 [-0.79, -0.32]** | -0.07 [-0.30, 0.16] |
| Endemics v arrived, beyond the continental contrast | -0.39 [-1.04, 0.26] | **+1.27 [0.74, 1.80]** | -0.52 [-1.05, 0.00], Holm .15 |
| Mean share, same archipelagos: continent > arrived > endemic | 97 > 82 > 97% | 94 > 90 > 97% | 7 > 6 > 3% |

Bold: Holm P < .05 over six.
- Pollination: endemics are back at the continental level, but narrow-ranged continental species show the same tendency, so nothing specific to islands is shown.
- AM: holds with one vote per genus (+0.75 [0.42, 1.08]), GIFT's own endemic flags (+1.17), without Hawaii, and leaving out any of the 25 largest families.
- N fixation: direction is a further loss; .03 with GIFT flags, .07 with one vote per genus. The source table scores Pilea (Urticaceae) as N-fixing, which looks wrong; without Urticaceae -0.69, P .02 (post hoc). Not a claim yet. One vote per genus reverses the arrival estimate (+0.46), so arrival is unsettled too.
- **Check of v113 P3 failed**: bilateral flowers do not lose endemism with distance here (+0.10 [-0.31, 0.51], 21 units). v113 P3 is dropped from the claims.
Limits: endemic = native to one archipelago, may be a relict; pollination mostly assigned by family; no partners measured; habitat (coastal arrivals) not separated; the 2025 preprint 10.1101/2025.08.15.670609 describes endemics v colonists without this test.
`Fig_two_steps` is the main figure draft (`figure.py`).

**Update (v117):** the AM filter-then-diversification idea was already proposed by Delavaux et al. 2021 (10.1038/s42003-021-02649-2). The AM endemic step survives removal of shore and water plants but shrinks by more than half and becomes unclear once growth form is held. The arrival steps for pollination and AM are robust.
