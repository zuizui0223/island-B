# Article B v201 — visitor replacement, functional opportunity and direct morphology

Exploratory continuation on the Article B research branch, not an Article A or
submission-main update. The estimand is realized visitation, not pollination
effectiveness, reproductive isolation, or a diversification rate.

## Source integration and support
- v200 primary network: 19,965 unique island × native plant × visitor edges.
- Galapagos: Traveset et al. 2013 (10.1098/rspb.2012.3040), original Table 1
  uniquely matched five compilation networks by plant and visitor counts (links
  exact or one different); GeoNames points hit the owner GSHHG polygons. +317
  novel edges. Flores Olesen et al. 2002 +6, hummingbird source +54. Primary
  total 20,342 edges on 125 islands.
- Named Japanese brood-pollinator links (+16) and Terceira (+105) are
  sensitivity-only; NZ museum has no novel eligible edge. Sensitivity total
  20,463. Hembry et al. 10.5061/dryad.1224pr2: 7 islands, 31 positive matrix
  cells, 155 individuals. Unnamed molecular clades are not assigned species.
- Strict different-single-island endemics: 19,592 candidate pairs, all 19,585
  frozen v199 pairs retained. Only 36 have observed classified partners on
  both sides; 19 at minimum 2 and 9 at minimum 3 visitors per focal plant.
  These counts describe pairs, not independent evolutionary events. Broader
  same-genus pairs: 464 at m2 and 319 at m3. Same-genus status does not prove
  sister relationships; do not conflate broad with strict endemics.
- Keasar 2026 Mendeley 10.17632/3jv3h7c3bh.1: metadata verified, file
  download HTTP 403, not integrated.

## Functional vs taxonomic replacement
Equal weighting of unique visitor identities. Each random cross-island draw
falls into mutually exclusive between-guild, within-guild different species,
or same-identity categories. Subtract the same probabilities from the observed
nonfocal-genus visitor pool of each island. Excesses sum exactly to zero.
Use the existing genus × geographical comparison balancing and genus/block
cluster intervals; compare matched same-species anchor separately.

Broad m3 319 pairs (135 units; covariate-complete terrain 131 units), 73 genera,
48 geographic pairs before complete-case filtering, 12 blocks.
Terrain-adjusted intercept estimates: between guild −0.08218, within guild
replacement +0.07163, identical +0.01055. This is evidence of functional
conservatism relative to the nonfocal pool, not a causal speciation test.
FD × observed local backup interaction +0.04648 for between-guild excess
(block CI 0.00351–0.08945); within-guild −0.04148 (CI crosses zero).
m2 and matched same-species anchor do not establish this moderation;
backup is observed local substitute availability, not measured fertility.
On matched m3 anchors (209 pairs), no clear excess specific to congeneric
rather than conspecific comparisons.

## Source-specific complementary observation
Hembry: five publicly range-verified single-island endemic Phyllanthus
hosts in Huahine, Moorea and Tahiti (POWO: P. grayanus, P. huahineensis,
P. nadeaudii, P. orohenensis, P. papenooensis). Seven different-island pairs:
four share a recorded Epicephala genetic clade, three do not. Sample sizes
1–16 per host. All partners in same broad functional guild. Molecular clade
identity is not necessarily species identity. A separate source-specific
illustration of both paths, NOT added to the fixed owner strict carrier.

## Correction to v200 morphology interpretation
The Safeguard tongue-length column is an ITD-based estimate, according to the
new EU trait release (Zenodo 18032357); all 1,696 overlapping female species
values are identical to the old release. Exclude those values from directly
measured tongue panels. The original primary compilation also contained
estimated and method-unclear records: 1,442 qualified rows, 1,046 explicitly
direct (six species), 289 estimated, 107 unclear. Thus v200 tongue
relationships cannot be called directly measured. Previous estimated results
are not independently confirmed by direct morphology.

Direct Zurich source (10.16904/envidat.676), 3,221 female bee measurements,
55 species; union with explicit primary rows 59 species (44 overlapping the
visitation network), 13 hoverfly species with complete proboscis components.
Hawkmoth direct Figshare 31343848 gives 300 species (449 positive values),
8 matched visitors. Direct bee m2 broad two pairs, m3 zero; no strict pairs.
No adequate direct mouthpart model at this stage.

Recorded bee ITD separately: 2,671 species (472 network matches);
broad m3 127 pairs, 56 balanced units, 28 genera, six geographic blocks.
Terrain-adjusted body-size niche shift excess ~ FD: beta 0.202,
genus CI [0.019,0.385], block CI [0.023,0.381]. m2 intervals less conclusive.
Interpret as size-based differentiation conditional on observed opportunity,
not proboscis divergence, trait matching or adaptation. Direct mouthparts
and matched single-island-endemic coverage are future priorities.

## Reproducibility
Public source acquisitions executed by GitHub Actions (runs 53090273103,
53090440791). Two unsuccessful Keasar runs 53090708042 and 53090874708.
The private owner joins and fits were executed locally (integrate.py fit,
dual.py, morphology.py). Owner input files and row-level derived tables
remain private; only aggregate normal equations, cluster score matrices,
source receipts, and public source example are committed. verify.py replays
156 fits from aggregates; it does not reproduce private joins or validate
their inputs independently. The encrypted private checkpoint retains
owner-derived tables for subsequent work.
