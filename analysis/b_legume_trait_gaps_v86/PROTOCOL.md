# v86: do legume traits break up on remote islands? (written before any gap was computed)
Seen beforehand: coverage only (height + seed mass known for a median 92% of native legumes per island in northern midlatitudes; 23% in the tropics, so no tropical test), and the flower-shape result on another branch (no break-up).
- Islands: northern midlatitude, >=8 regionally native legumes with both traits, >=60% of the island's native legumes covered.
- Space: log10 height and log10 diaspore mass (Diaz et al. 2022), z-scored over the northern species pool.
- P1 gap: longest edge of the minimum spanning tree joining the island's legumes (largest break). P2 spread: mean distance to the centroid (diversity).
- Null: 499 draws of equally many species from the WCVP-native legumes of the same WGSRPD level-2 region with both traits (pool >=60 species). Outcome = standardized effect size (SES).
- Model: SES on log10 distance to continent, with log area, log native richness and four climate axes; standard errors clustered by spatial block. Support: >=100 islands, >=20 blocks.
- P1 and P2 supported only if the 97.5% interval excludes zero. "Breaking up" = P1 rises. Sensitivities, reported and not used to rescue: level-1 pool; draws weighted by the number of level-3 regions occupied; coverage >=80%; islands >50 km; herbs only.
- Secondary, descriptive: share of woody species, median height, median seed mass along isolation.
Limits fixed now: native status is regional, records are not true absences, two traits only, trait-covered species are the commoner ones.
