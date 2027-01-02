# B v230 — measured within-guild niche disparity and geographic endemic allocation
B only. Main / A v09 untouched.

## Public data integration
Acquisition workflow fetched the originals for:
- EuPollTrait 2026 (Zenodo 18032357): female ITD directly measured, positive
  specimen count; literature hoverfly body length recorded as numeric or midpoint
  of a range. **EuPollTrait tongue values are ITD-derived estimates**, excluded.
  1,755 measured female bee species (200 exact named visitor matches, 1,892 edges);
  912 fly body-length species (107 matches, 979 edges).
- Borges et al. 2020 (Figshare 7100525): female specimen ITD only, 263 taxa
  (2 exact matches). Estimated foraging/homing distances excluded.
- LepTraits 2022 (Figshare 19874602): consensus source-reported wingspan or
  available sex-specific ranges, 8,194 species (202 exact matches, 947 edges).
  Wingspan is a size axis, not direct body mass or measured movement.
- Kendall et al. 2022 (Figshare 18857654): original 425 foraging records (same
  source as v224), extended from realised maximum to separately reported typical
  (mean/median/typical); exact female only, positive values, publication weighted.
  Typical 30 species (17 exact matches, 1,010 edges), maximum 47 (20, 1,109).
  Not a measure of overwater crossing, dispersal or pollen dispersal distance.
- Hausharter et al. 2023 (Dryad n8pk0p30x / Zenodo mirror): literature mobility
  category only, with EuPollTrait flight-behaviour category in separate sensitivity;
  categories are not direct movement. Moth morphology and Mendeley requests
  did not return original data; not counted.
- Retained previous actual bee ITD, bee/hoverfly/hawkmoth mouthpart measurements,
  AVONET directly measured (no imputed species) culmen, mass and HWI; HWI is
  flight morphology only. Exact species join, source summaries median across
  sources. No species/genus allometric imputation.

Combined bee ITD 2,907 species, 236 observed named visitors/2,192 links;
direct mouthpart/bill 29 bees / 11 hoverflies / 10 Lepidoptera / 68 birds
matched. Body (measured ITD, fly body length, bird mass) and body+wing
(measured reported Lepidoptera wingspan) are explicitly separate panels.

## Estimands and carrier
Pooled named network: 2,236 observed native plant-island profiles over 101
eligible islands; exact dated congener or <=20 Myr plant pairs, including
same-species between-island controls. 1,092 distinct eligible species-island
pair observations have at least one shared guild with measured support.
Original individual-study carrier: 350 eligible pair incidences, distinct
from pooled analysis but overlapping literature; no climate completeness
requirement. Body+wing: 983 pair rows, 371 plants, 64 islands / 19 archipelagos,
446 oceanic rows; 230 same-species between-island pairs in all
origins; body 842 rows, 327 plants, 54 islands / 18 archipelagos.
Mouth 261 rows/35 islands/13 archipelagos; actual foraging typical 294
and maximum 359 rows/35 islands/13 archipelagos.

Guild TV of full observed profiles is distinct from trait disparity conditional
on a shared measured guild. Within each guild, distribution of measured
visitor traits represented by equal distinct-visitor mass, Wasserstein 1
on empirical measurement-axis percentile ranks and log trait scale.
With >=50% of recorded visitors covered at each endpoint in an eligible
guild, weight by shared guild mass; require >=50% eligible shared mass
covered, and report supported overlap and coverage (unmeasured interactions
not zeros). Different physical traits across guilds never compared
numerically. A conditional 64-draw permutation of trait ranks among the union
of observed measured visitors preserves the two observed identities/degrees
and yields expected within-guild disparity, not a random local community null.
The difference measures trait disparity beyond the taxonomic turnover
actually observed. Single-measured profiles allowed but degree>=2 observed
visitors, >=2 measured visitors, alternate phylogenetic tree, congener,
source-local and oceanic restrictions checked.

Geographic tests compare (1) within-island near relatives both strictly endemic
versus other known native pairs; (2) between-island near relatives both
strictly endemic, reciprocally absent in the current island native ledger,
versus other known pairs; (3) between-island distinct congeneric vs same species
in the identical genus x island-pair stratum; (4) actual foraging-range magnitude,
and nonfocal context (exclude focal genera), with fragment interaction.
Strict status and ledger disjointness are contemporary distribution measures,
not observations of ancestral geographic speciation. Same pair outcome
carrier, island-pair weighted regressions, archipelago/genus(-pair) clustered
intervals, within-archipelago and common-archipelago scale interactions.
Genus-pair clusters may share genera, limited archipelago replication.
Raw joins private; Actions tests numerical replay of anonymous cross products.

## Ecological results
Main all-origin, <=20 Myr, at least two recorded visitors per plant:
- Body+wing between-island separately-endemic indicator: standardised beta
  +0.04 [-0.03,+0.10] for guild TV, -0.17 [-0.29,-0.05] for within-guild
  measured trait disparity and -0.25 [-0.37,-0.13] for excess over identity-fixed
  trait null (105 units/8 archipelagos). Within-archipelago: -0.18
  [-0.24,-0.12] for excess; full model -0.16 [-0.26,-0.07].
  Body only: excess -0.18 [-0.30,-0.05] (97 units/6 archipelagos),
  within-archipelago -0.05 [-0.10,-0.01], full model -0.07 [-0.16,+0.01].
  Thus compatible with within-guild functional conservation, not stronger
  adaptive niche sorting of geographically exclusive relatives.
- Within island, body-only: strict endemic flag +0.12 [+0.02,+0.22] for
  guild TV, +0.04 [-0.28,+0.36] for excess (128 units/11 archipelagos).
  Body+wing within excess -0.05 [-0.32,+0.22] (136 units/12).
  Direct scale-by-status interactions, with different scale-specific status
  definitions, do not establish a general scale reversal.
- Oceanic-only body+wing, degree>=1 between: excess -0.48 [-0.57,-0.40],
  within-arch -0.48 [-0.54,-0.42], 43 units / 5 archipelagos. Degree>=2
  only 26 units / 4 archipelagos, insufficient for main model. No independent
  oceanic-only confirmation of main effect.
- Common genus x island pair same-species control (all-origin body, degree>=2):
  20 units / 5 archipelagos, distinct vs same plants guild TV delta +0.025
  [-0.042,+0.091], within body disparity delta +0.070 [-0.065,+0.205].
  Oceanic-only 8 units / 4 archipelagos, +0.039 [-0.041,+0.118] and
  +0.088 [-0.099,+0.274]. Neither difference is established. Strict-exclusive
  matched control only one unit. Mouth and direct mobility matched
  geographic comparisons sparse; no evidence that they predict speciation.
- Mean actual foraging range in <=20 Myr all-origin pairs is negatively
  associated with same-guild raw movement disparity (maximum, within island
  -0.76 [-0.99,-0.52], 59 units/9 archipelagos). But identity-fixed null
  disparity is also negatively related (-0.82 [-1.07,-0.57]); residual
  association +0.09 [+0.01,+0.17]. Typical likewise raw -0.67
  [-1.17,-0.17], excess -0.12 [-0.31,+0.06]. Mathematical coupling and
  shared visitor identities/measurement support can explain the raw
  association. No robust geographic endemicity relationship; exploratory
  interactions on near relatives not confirmed by nonfocal context or
  oceanic-only exact carrier. Foraging range must not be called gene flow.

The novel broad comparison is replacing inferred pollination guild membership
with **measured trait distributions inside each shared guild**, while
distinguishing geographic differentiation from adaptive specialization.
Prior studies provide raw trait data; the linked owner geographic pair
comparison is new. Results support a working possibility, not proof of
evolutionary causation. Broad, source-local and strict-oceanic sensitivities
with insufficient support are retained, not reclassified as null evidence.
