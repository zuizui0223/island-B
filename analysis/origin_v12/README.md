# Tropical floral neighbourhoods | origin sensitivity
Exploratory check of how much unclassified contribution would have to come from introduced species to exceed half of the total allocation. Run `python3 analysis/origin_v12/influence.py` from the repository root. No dependencies outside the standard library.

The denominator is 106 tropical islands, equally weighted. For each rare profile with a one-trait neighbour in the five mainland candidate regions, a gap occurs when no neighbour is shared between the island and candidate pool. Island species outside the candidate pool that fill a gap split credit equally among supporting genera and then among supporting species within each genus. Values are coverage percentage points. The Hawaii check uses island sums before dividing by the remaining island count.

Known native includes endemics. Outside refers to unresolved island records outside the recorded WCVP native level-3 range. Range mismatch counts use only geographically comparable records. Another island in the same botanical region is a comparator only. No status is transferred. The majority threshold assumes all unresolved contributions outside the focal set are native. This is a sensitivity calculation, not an origin estimate. The endpoints of the feasible interval are allocation bounds, not confidence limits.

Only aggregate inputs are provided. The upstream roster reconciliation and species-level allocation require owner-held archives. No source rows or island identifiers are included.
