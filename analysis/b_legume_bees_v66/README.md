# v66 (bees) result: a large-bee filter on island legumes is not supported

Numbering: a separate `b_legume_phylogeny_v66` exists on another branch; this one is `b_legume_bees_v66`. Protocol frozen first (previous commits). GitHub Actions run 51883915383, public data only; `RESULTS.csv` is in artifact 17887251144 (ZIP SHA256 e590c7ca...). 274 islands matched; 92 northern midlatitude and 114 tropical eligible.

| Legume share, points per doubling of large-bee species | Northern midlatitudes (90 islands, 28 blocks) | Tropics (114, 44) |
|---|---:|---:|
| **P1** large bees, other bees held (97.5%) | **0.08 [-0.96, 1.11]** | 0.36 [-0.40, 1.12] |
| Large bees alone (95%) | 0.13 [-0.63, 0.89] | 0.05 [-0.66, 0.75] |
| *Bombus*, other bees held (95%) | 0.11 [-0.63, 0.86] | -0.66 [-1.91, 0.59] |
| *Xylocopa*, other bees held (95%) | 0.99 [0.12, 1.86] | 0.26 [-0.38, 0.89] |

**Decision: not supported.** P2 was not testable (9 well-sampled northern islands without *Bombus*; 10 needed).

- Without adjustment, northern islands with neither *Bombus* nor *Xylocopa* do not have fewer legumes (median 8.6%, 14 islands) than islands with both (10.1%, 29) or with *Bombus* only (6.3%, 33).
- *Xylocopa* was a reported test, one of several, uncorrected. Without records flagged uncertain it falls to 0.49 [-0.49, 1.47]. *Xylocopa* and legumes may share a preference for warm, dry places that the climate axes do not fully remove.
- Large and other bee richness are strongly linked (variance inflation 4.3), so intervals are wide. Not evidence of no effect.
- Bee size was assigned by genus. A missing record is not absence. Presence of a plant says nothing about its seed set.
