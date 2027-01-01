# Article B v203 — reproductive assurance gates functional divergence

Research branch only; no Article A/main edits. Uses unchanged v202 native-
visitation backbone (20,353 distinct links, 125 islands), not an independent
replication or experimental test of speciation. The B native roster is
51,881 species across 425 islands; not every roster island has visitation
data. DB2 v10 is a read-only input, not a changed A database.

## Source integration
- Owner DB2 v10 direct-original vs direct-plus-provisional-source categories:
  exclude mixed/variable, facilitated-only, delayed and ambiguous states
  rather than classify as absent. Unambiguous autonomous capacity:
  3,674 -> 3,820 total taxa; 408 -> 430 with matched observed visits.
  SC: 6,671 -> 7,104 total; 624 -> 673 with matched visits. Do not equate
  SC with autonomous reproduction or assume every owner direct category
  has a quantitative field experiment. All sources retain original
  provenance/conflicts; DB2 candidate is a sensitivity.
- DB2 v10 actual experimental table ledger: 110 relevant unique rows / 100
  accepted species (6 primary sources) with bagged autonomous production
  and manual outcross production measured at the same endpoint. Compute
  bounded ratio (0–1), median within source then species. Known Aechmea
  distichantha agamospermy example excluded; Pohnpei restricted to four
  indigenous species, no naturalized/invasive experiments. Mixed fruit
  and seed endpoints are dimensionless contrasts, not the same biological
  rate; assays not all local or in native populations. Distinct endpoints
  from pollen deficit and exclusion/open. Retain earlier value where 18
  species overlap; +82 to 476 -> 558 quantitative species, 356 native-roster
  and 97 observed-network taxa (previous 285 and 61). The expanded source
  is corroborative, not independent; sources may share studies.
- Exact supplementary workbook for Razanajatovo 2016 (1,752 spp; doi
  10.1038/ncomms13313) identified from JATS original but download truncated/
  HTML/errors in both acquisition runs; no values added from this attempt.
  2018 Dryad 401 and Galapagos 2012 EuropePMC 500, not integrated. Receipts
  retained. Earlier source-backed 476-species subset was already available.
- Primary experimental table examples: Gesneriaceae (10.1111/1365-
  2745.12457, Table 3; bagged / outcross fruit set), Pohnpei (10.1093/
  aobpla/plab038, Table 4; seeds). A source's measured ratio is not inferred
  from binary classifications. Assays projected across species distributions,
  not measured in every island or at time of visitation.

## Estimand and results
Across-island congeneric comparisons with a same-plant observed geographic
anchor (same species present in both islands). Equal geographic-pair
weight, genus × geographic-pair units, block and genus clustered intervals.
Use m1/m2/m3 observed unique visitor support per plant; compare the exact
three-component probability partition (different guild, within-guild
replacement, same identity). Separate focal species measures from
nonfocal-genus contextual measures; >=5 native species / 3 genera or
>=3 observed native species / 2 genera, both islands. The response is
realized visitation, not reproductive isolation. FD = nonfocal guild
diversity; independent of focal pair outcome construction. Predetermined
geography/effort covariates, local backup, geographic distance, outer gap,
nearest island, terrain fragmentation and climate heterogeneity.

- Quantitative expanded m3 native context, same-species anchor: 70 units,
  17 geographic pairs, 50 genera, 8 blocks. Standardized AF × FD
  coefficient −0.04620, block CI [−0.08261, −0.00978], genus
  [−0.08808, −0.00431]; full terrain −0.04625, block
  [−0.09103, −0.00147], genus crosses zero. Original −0.04562,
  block [−0.07211,−0.01913]. Expanded m2 101 units: terrain −0.05512,
  block [−0.08759,−0.02265], genus interval marginally crosses zero.
  This is a negative moderation of FD-associated guild divergence, not
  evidence that assurance increases speciation. Pair-level assay values
  both sides: 16 m1, 11 m2/m3, zero strict single-island-endemic pairs.
- Fixed common 410 species with both candidate binary and quantitative
  expanded values: m3 same 70 units. Binary AF×FD −0.04233, block
  [−0.07053,−0.01416]; quantitative −0.04667 [−0.08563,−0.00771].
  Seven estimable omit-block fits all negative for each measure
  (quantitative range −0.05474 to −0.01934); eighth deletion lacks
  sufficient support. Full terrain 5/5 estimable negative. Joint models
  do not separate these highly correlated measures (species r=0.808).
  The wide unmatched binary observed-context panel has positive estimates
  against a nonfocal pool; anchor/common-species result differs. Do not
  interpret unconditional binary state as stronger causal evidence.
- Positive pollen-deficit association (observed nonfocal species context,
  m3 anchor, 61 units, main +0.0749 [0.0455,0.1042] in FD model).
  Full adjustment and common assay carrier reduce identification.
  Distinct endpoints, context not focal experimentally measured fitness.
- Directional retained-host comparison uses reproductive trait only of
  reference host and not unmeasured replacement congener. m3 expanded
  quantitative only 20 units; binary 41 before complete-case aggregation.
  These do not establish a causal individual-level mechanism. No additional
  strict endemic pollination links from this round, no direct gene flow/
  reproductive isolation measurement. Use broad same-genus comparison,
  not sister-species or diversification-rate claims.

## Reproducibility
Run `db2_experiments.py`, `assurance.py`, `anchor.py`, `common.py`,
`robust.py`, `verify.py private_inputs/v203_owner`, then `pack.py`.
2,247 fits were numerically replayed against aggregate equations locally.
143 selected primary/region sensitivity fits (selection by fixed source,
threshold, matched context and model, never by significance) replay on
GitHub Actions without private rows. Full parameter estimates, nonfit
statuses and moments retained in authenticated private owner checkpoint.
Source Actions runs 53095100848 and 53095490047. No native/endemic
classification change or Article A update.
