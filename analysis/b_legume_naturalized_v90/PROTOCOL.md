# v90: does the tropical refill of legume function survive when only naturalized legumes count? (written before GloNAF was joined)
v89 found, as an uncorrected regional result, that introduced legumes add more functional diversity on remote tropical islands (+17.6 per unit log10 km [6.0, 29.2]). Its introduced records include cultivated plants. This is a robustness check on the same islands, not an independent confirmation.
- GloNAF 2.02 (Zenodo 17105725, CC BY 4.0, MD5-pinned). An introduced legume recorded on an island counts only if GloNAF lists it as naturalized or invasive in a region whose polygon holds the island's coordinates (within 0.1 degree). Accepted species names; no synonym guessing.
- Islands outside every GloNAF polygon are dropped. The v89 estimate is recomputed on the retained islands, so sample change and origin change are separated.
- Everything else as v89: traits, tree, controls, clustering, 60% coverage gates.
- **Decision (tropics)**: stands if the 95% interval for the slope of gain is above zero. Support: >=100 tropical islands, >=30 blocks; otherwise undecided.
- Secondary: all regions; northern midlatitudes; tropics minus north; only GloNAF regions <=50,000 km2 (closer to island level); leave out each WGSRPD level-1 region in the tropics; number of naturalized legumes; adjusted FD by distance band.
Limits: a GloNAF region can be an archipelago or country; absence from GloNAF is not proof of cultivation; introductions follow people.
