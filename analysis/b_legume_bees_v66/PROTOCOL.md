# v66 protocol: do legumes thin out on islands with few large bees? (fixed before any v66 estimate)

Already known: in article A, northern islands with fewer bee species have more shallow or open flowers; a recorded-*Bombus* composition test there lacked support (17 strict islands). That programme decided against further *Bombus* tests of floral depth on this source. This is a different outcome (legumes) and the only bee test planned for B. Legume share against bees has not been looked at.

**Data, all public.** Marshall et al. 2026 island bee checklist (doi:10.5281/zenodo.23222636, Data.zip SHA256 76c05d28...). Native plants as in v59 (regional WCVP). An island matches a bee unit when its centre lies in one bee-island polygon and the two areas differ by at most 25%; ambiguous matches are dropped.

**Bees.** Exact binomials flagged native; the source's "uncertain" flags are kept (dropping them left 17 islands) and dropping them is a sensitivity. *Large bees*: Bombus (without social parasites), Xylocopa, Anthophora, Habropoda, Amegilla, Eucera, Tetralonia, Tetraloniella, Centris, Epicharis, Eulaema, Eufriesea. Set by genus from typical body size, not measured here.

**Islands.** 30+ native plant species, 10+ bee records, 1+ native bee. Primary region: northern midlatitudes. Tropics reported separately. Needed per region: 50 islands, 10 blocks.

**Model.** Legume percentage of native species; OLS, block-clustered t intervals. Adjusted for log isolation, log area, log native plant richness, log bee records and four climate axes.
- **P1.** log2(large-bee species + 1), *with* log2(all other bee species + 1) in the model.
- **P2.** *Bombus* recorded or not, with log2(all bee species + 1) in the model, only where bee coverage is 0.8+; needs 10 islands with and 10 without, in 5 blocks each.

**Decision.** Pollinator filter supported if P1 is above 0 with a 97.5% interval excluding 0, and the same model for Asteraceae (open flowers, many small visitors) does not show an equal or larger effect. P2 alone gives "suggestive". Otherwise not supported. Too few islands: not testable.

**Reported.** Large bees without the other-bee term; Xylocopa alone; Bombus alone; variance inflation; leave-one-block range. A missing record is not proof of absence.
