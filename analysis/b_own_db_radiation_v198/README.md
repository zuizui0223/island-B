# v198: functional opportunity, backup and autonomous reproduction across island congeners

Exploratory Article B only; no change to Article A or main.
Native roster frozen to 51,881 angiosperms / 425 islands. Cross-sectional
associations, not direct reproductive isolation, speciation rates, or sister-pair inference.

## Sources and joins

- Doré, Fontaine & Thébault: https://doi.org/10.5281/zenodo.4300427
  55,276 rows, 299 local network IDs, 84 publication labels. No coordinates
  in acquired file. Only 17 network IDs explicitly verified to a single island
  included. Tenerife: https://doi.org/10.1111/jbi.13615; Lesvos:
  https://doi.org/10.1038/s41467-018-03448-w. No inference from archipelago alone.
- Kaiser-Bunbury et al. 2017, https://doi.org/10.1038/nature21071:
  IWDB workbook, 64 repeated networks on Mahé, named species mapping,
  positive interactions only. Doré and IWDB overlap; deduplicate edge
  identities for degrees and canonicalize the repeated study DOI.
- BSdb https://github.com/dirtyplants/BSdb pinned 9e87946d1e3121d39e657b702cf9f92ccc10936e:
  3,609 rows. Source TNRS accepted names exactly joined to fixed native roster.
  617 species with unambiguous symmetry and species-level trait-source field;
  that field may describe multiple traits, not independently audited axis by axis.
  558 species with manual fruit-based self/cross index 1-ISI (negative ISI can
  yield ratio >1). This is compatibility, not autonomous reproduction.
  V197 direct autofertility data kept separate.
- Confirm island polygons by exact gazetteer point where study explicitly
  names a single island, Lesvos via published coordinate. Five island identities
  matched, four with added edges; 516 distinct novel edges, 16,581 -> 17,097,
  123 islands remain. Targeted addition, not all 299 networks geolocated.

## Design and results

Nonfocal guild Simpson FD excludes entire focal genus. Same-guild backup
is fraction of classified distinct visitors with another classified visitor
in their guild, averaged equally over nonfocal plant genera. Not measured
pollination effectiveness. AF/compatibility context excludes focal genus;
requires >=5 measured species, >=3 genera on each island. Distance <=1000 km.
Island pair x genus equal geographic-pair weights; separate genus- and
15-degree midpoint spatial block-clustered intervals. Equal-count Hellinger
distance from hypergeometric expectation at 2/3 classified distinct visitor
IDs. Anchor contrast subtracts cross-island conspecific profile dissimilarity
for one or both focal species on same island pair. This requires range overlap
and cannot establish strict disjoint endemic differentiation.

- Strict single-island endemic congener pool 19,585 (preserved). 36 both observed
  profiles (vs 32), 19 at >=2 each (vs 16), 9 at >=3 (vs 7).
  Only 4 strict pairs had matched BSdb symmetry; no global joint test.
- Broad congeners: 812 both profiles, 377 at >=2, 262 at >=3.
  Anchor 237 pairs/107 units at 2, 156 pairs/75 units at 3.
  Both AF and backup at >=3: 53 units/8 blocks.
- At 3 adjusted FD +0.036 (block 95% CI +0.012,+0.061) before backup; not
  universal positive. FD x backup +0.062 (+0.017,+0.107; genus +0.027,+0.097)
  in geography model, at 2 +0.065 (+0.032,+0.098). AF x FD -0.037
  (-0.052,-0.021; genus -0.069,-0.005) joint >=3; at 2 -0.051
  (-0.097,-0.005; genus -0.110,+0.008).
  AF interaction negative in all estimable leave-block-out fits, but after
  extra geography adjustment the >=3 AF CI spans zero. Manual compatibility
  gives inconsistent moderation. Floral symmetry association close to zero
  in broad congeners (466 units, 14 blocks).
- Coefficients per SD of standardized predictor product, in raw Hellinger
  difference units. Neither interaction alone proves simple slopes.
  Two contextual channels: backup may enable differentiation in diverse
  visitor assemblages whereas autonomous selfing may weaken dependency on FD.
  No direct floral mediation, fitness, selection, gene flow or reproductive
  isolation claim.

## Reproduction
Source download workflow b-v198-pair-source.yml. Private joins owner-side:
pairs.py then sensitivity.py. verify.py replays aggregate weighted estimates
and both clustered intervals in results/pairs.json.gz; does not rerun private
joins. 75 model fits. Unfit support cells not treated as zero effect.
No private native/endemic roster rows in Git.
