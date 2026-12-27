# v104: does seed production suffer from missing pollinators on islands, within the same genus? (written before any effect size was compared)
Seen beforehand: numbers of experiments only (563 on land masses <100 square degrees; 22 legume, 7 legume species). Article A already used the same data (GloPL) for a distance gradient across all plants (supported; not supported for supplemental pollen alone; no moderation by symmetry). This test asks something else: same genus, island against mainland. It must not be presented as independent of A.
- Data: GloPL public copy, commit abbe193. Effect = log response ratio, hand-pollinated over natural; larger = more pollen-limited. Effects averaged within publication x species x site x response type x treatment type.
- Island: site not on one of the six main continents (article A's corrected distances, >0 km) .
- **P1 (all plants)**: genera with both island and mainland experiments. Genus fixed effects, response and treatment type, weight 1 per publication, clustered by publication. Island minus mainland, 95%. Support: >=20 genera.
- **P2 (flower type)**: P1 x bilateral flower (Wang, genus >=90%). Prediction: larger island excess in bilateral genera.
- Secondary: supplemental pollen only; sites >200 km from a continent; without New Zealand; species in place of genus; genera with autonomous selfing against none, where known.
- Legumes: described species by species, not tested.
- Second question, occurrence: among the 88 legume genera of v101, does autonomous selfing (B's trait table, any species in the genus) predict presence beyond 1,000 km? Run only if >=8 genera fall in each class.
