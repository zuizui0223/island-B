# v102: does the 1,000 km seed-mass gate survive relatedness and a second source of island floras? (written before either test was run)
v101 found, post hoc, that heavy-seeded legume genera persist beyond 1,000 km in the tropics while light-seeded ones drop out. The cut and the direction are now fixed.
## A. Relatedness (same islands)
Genus-level log-odds change beyond 1,000 km (v101 two-step) regressed on log seed mass and genus pool size by phylogenetic GLS (Pagel's lambda by maximum likelihood, known sampling variance added). Tree: dated matK legume tree, Papilionoideae_phylogenomics commit 1831a83, one tip per genus. **Passes** if the 95% interval for seed mass is above zero. Also at lambda = 1, and within Papilionoideae.
## B. GIFT island checklists (floras and checklists, island-level native status, not GBIF records)
- Entities of class Island, suitable geometry, unrestricted, vascular plant lists with native status, |latitude| <= 23.5, >=50 native species. Native genus = any species flagged native. Families from WCVP genus names.
- Same genera rules, traits, source pools and distance calculation as v101; controls log area, log native richness, absolute latitude; clustering by genus and 10-degree cell.
- **Passes** if seed mass x (>1,000 km) has a 95% interval above zero. Support: >=15 islands in >=8 cells beyond 1,000 km; otherwise undecided.
- Secondary: GIFT islands with no counterpart among the v101 islands (within 30 km and area ratio 0.8 to 1.25); without the Pacific (longitude 130 E to 80 W); cuts at 500, 750, 1,500, 2,000 km and the best-fitting cut between 100 and 3,000 km; sea dispersal, height, nodulation, functional isolation; genera flagged naturalized in GIFT.
## Reading
Both pass: main result of B. Only one: reported with that limit. Neither: dropped as a claim.
GIFT and GBIF/WCVP are different sources but share many real islands, so B tests the data, not a new set of islands, except in the no-counterpart subset.
