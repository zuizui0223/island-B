# v60: does sea dispersal change which legume flowers remain on remote tropical islands? (exploratory)

Follows v59. No manuscript change; only aggregates are written. The flower comparison was run after a look at the raw cross-tabulation of drift and other legumes, so colour and symmetry were not chosen blind. Three outcomes, no multiplicity correction.

## Inputs
v59 native records (regional WCVP status), 50+ native species per island, tropics. Symmetry: Wang snapshot, species match only. Colour: `resolved_direct_species_trait.csv.gz` in `zuizui0223/island`, single-state values. Dispersal: Jin et al. 2026 (doi:10.1111/nph.70967, github.com/jinlu01/Seed_dispersal_mode, commit 17352596), species with one unanimous mode.

## 1. Published dispersal data agree with v59
Hydrochorous share of legumes with a known mode: +0.54 log-odds per SD of isolation [0.30, 0.78]; 17% on the nearest quarter of islands, 44% on the farthest (327 islands). The hand-coded genus list is not used here.

## 2. Flowers along isolation (`results/ISLAND.csv`)
| Group | Yellow or orange | Bilateral |
|---|---:|---:|
| All legumes | -0.13 [-0.25, -0.00], 59% to 43% | +0.15 [0.02, 0.29], 72% to 84% |
| Non-drift legumes only | -0.12 [-0.26, 0.03] | -0.00 [-0.17, 0.16] |
| Non-legumes | -0.00 [-0.11, 0.10] | -0.01 [-0.11, 0.08] |
| All native species | -0.04 [-0.12, 0.04] | -0.02 [-0.10, 0.07] |

Log-odds per SD; percentages are raw means of the nearest and farthest quarters. White shows no clear change among legumes.

- Bilateral legumes become relatively **more** common with isolation. This is opposite to the idea that remote islands lose papilionaceous flowers first. The rise is absent among non-drift legumes, consistent with a change in which legumes are present.
- The yellow decline is marginal and is not clearly tied to drift genera.
- The flora as a whole does not change detectably in colour or symmetry.

## 3. Species pools (`results/SPECIES_POOL.csv`)
Drift genera are more often bilateral (+24 points, genus-bootstrap [5.5, 39.6]) when species are weighted equally, but not when genera are (+8 [-7.5, 20.5]). Colour differences are uncertain either way. Only 16 to 19 drift genera inform these contrasts, so flower form and dispersal cannot be separated from ancestry.

## Limits
Colour is known for about 24% of tropical native legume species. Dispersal modes are known for 18% of species (42% of records). Symmetry is known for about 78%. No pollinator data.
