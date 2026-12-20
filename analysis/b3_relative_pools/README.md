# B3 | Relative candidate pools after removing observed fillers

The 11-island analysis does not predict the native wins. The two additional native wins in the 13-island analysis depend on provisional classifications. Treat these results as exploratory out-of-block diagnostics on existing islands.

## Definitions
- D is mean introduced minus native phylogenetic distance to missing mainland neighbours. Average species within origin and island × target × floral profile, then average matched cells equally per island. Positive D favours introduced. The outcome concerns distance, not total filling events.
- For both origins remove the full local mainland donor list, conflicting statuses and all matched fillers across both trees and islands. For **wide** also remove all recorded tropical fillers in both v19 tree tables, including unmatched records. Review retains just the matched-filler exclusion. The global exclusion list uses observed identities from the entire panel. This is retrospective validation.
- Count each resolved taxon once if all combinations of its recorded floral states differ on exactly one of three axes from a common rare profile. Gaps include any rare profile with a missing mainland neighbour and no shared neighbour. Target restricts to the observed matched targets. Eligibility counts taxa with usable traits before the gap filter. Zeros indicate no documented candidates.
- Rooted Faith PD sums unique edge lengths. For unmapped species with congeners, add expected uncovered edge length under independent uniform congeneric placements. Other unmapped species only contribute to richness. Direct uses mapped tips alone.
- Tag uses island status records and checklist additions. See [v24](../b3_pool_validation/) for trait coding, Hawaiian and Philippine checklists and sources. Include Hawaiian nat records, naturalized Mindanao Asteraceae and GloNAF naturalized or invasive records with accepted WCVP species and restricted island matches (both overlaps ≥0.9, IoU ≥0.8, named aggregates excluded). Range also allows WCVP regional assignments on recorded taxa. MA adds provisional Ambon and Mindanao contrasts. The underlying outcome panel follows sample.py for both origin treatments.

## Validation
For richness S and PD use (introduced − native)/(introduced + native), zero for two zeros. Both averages the two relative indices. Fraction compares S/eligible, coverage compares eligible counts. Native and introduced are separate PD benchmarks. Fit one linear predictor at a time for D with equal total weight per training block. Use training mean if constant. Score sign by island and RMSE with equal original block weights.
Purge holds out each spatial block and removes training islands sharing matched fillers or missing comparator species. Block skips species removal. Arch additionally groups Hawaiian test islands. Strict extends purge to pool species and skips folds with fewer than two training blocks. Three holds Jamaica, Mindanao and Ambon out jointly with species removal.

| ALLMB gaps wide purge | S | PD | Both | Native PD | Always introduced |
|---|---:|---:|---:|---:|---:|
| Base tag | 8/11 | 8/11 | 8/11 | 9/11 | 9/11 |
| MA range | 11/13 | 9/13 | 10/13 | 8/13 | 9/13 |

S recovers 0/2 and 2/4 native wins respectively. ALLOTB gives the same S counts. In MA, S falls to 8/13 for matched targets and 2/3 for the joint test (all predicted native). Strict wide gaps can score just 2 base and 6 MA islands. Coverage differs strongly by origin. Small training sets and extrapolation make absolute distances unstable.

## Reproduction
Run python3 check.py here for all aggregate scores. The JSON stores correct and incorrect introduced counts, correct and incorrect native counts, weighted squared error and total weight. Actions checks these summaries and recomputes scores. Restricted inputs and island outputs stay outside GitHub. In the private project root place scripts in v25 and run python v25/expand.py then python v25/validate.py with the existing v19–24 data, flora, tree and trait caches listed in base.py and expand.py. Requires pandas and numpy.
