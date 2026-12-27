# v109: does the ~1,000 km break show in island floras of GIFT, and do seed dispersal modes explain it? (written before either was computed)
v108: the departure of island plant types from the mainland mix jumps by 6.7 points near 955 km. The cut is now fixed at **1,000 km** and the direction is fixed (up).
## A. GIFT (all latitudes; entities of class Island, vascular plant lists with native status, >=50 native species)
Same types, source rule and draws as v108. Model: departure on log distance, a step at 1,000 km, log area, log richness, |latitude| and its square, sine and cosine of longitude, climate-zone effects; errors by 10-degree cell.
- **Passes** if the step's 95% interval is above zero. Support: >=15 islands in >=8 cells beyond 1,000 km.
- Reported beside it: step in the number of types (SES); the searched break of v87 with its P; islands without a v108 twin; without the Pacific; tropics.
## B. Dispersal (first data set, then GIFT the same way)
Mode per species (Jin et al. 2026), else the genus's mode (>=70% of its species): wind, animal, sea, self. Species with both a plant type and a mode.
- **B1**: step at 1,000 km in the island share minus the mainland share of each mode. Predictions: self down; wind, sea and animal up. Four tests, Holm .05.
- **B2, main**: the departure is recomputed against draws that take as many species of each mode as the island has. If dispersal explains the break, the step shrinks. Explained share = 1 - (step with matched draws / step with plain draws). **Passes** if the shrinkage has a 95% interval above zero (block-clustered) and the explained share is >=25%.
- Reading: A and B2 pass: B's main result is the break and its dispersal mechanism. A only: the break without the mechanism. A fails: the break stays a pattern of one data set.
Limits: dispersal mode is a coarse class; a mode in the list is not proof of how a species reached an island; GIFT shares islands with v108; regional (first data) or list-level (GIFT) native status.
