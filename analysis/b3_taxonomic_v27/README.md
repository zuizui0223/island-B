# B3 v27 | Taxonomic coverage and sensitivity to unobserved candidates

The availability of floral records depends on origin even within families. Candidate richness alone remains an unreliable guide to the more distant group on the 11 core islands. There are two separate analyses here.

## Coverage audit

Use the archived chapter 1 status flora for the same 11 island IDs as v26. This earlier source lacks labelled introductions on two islands. Do not interpret its counts as the expanded v26 pool. Keep explicit nonconflicting native or introduced species resolved unambiguously by WCVP in families with at least one recorded complete profile. Require direct, medium/high records on all three axes (colour, form, symmetry). Multiple states qualify as coverage. Count each accepted species once. Exclude 147 species with both origins from the origin comparison.

Compare only strata with both origins. Condition on each stratum's number of introduced species and number with complete profiles. Convolve hypergeometric distributions to obtain the one-sided probability of at least the observed number of documented introduced species. The frequency analysis matches number of islands recorded. The where analysis matches the actual set of recorded islands. These are associations under conditional exchangeability, with no adjustment for the four exploratory comparisons.

| Strata | Introduced complete | Native complete | Introduced null mean | One-sided P |
|---|---:|---:|---:|---:|
| Family × frequency | 118/536 | 56/2014 | 59.89 | 2.93e-32 |
| Genus × frequency | 25/159 | 15/387 | 19.07 | 0.0134 |
| Family × island set | 48/233 | 4/360 | 26.00 | 2.56e-14 |
| Genus × island set | 3/27 | 0/42 | 1.60 | 0.150 |

Separately test how often two covered species share a family, shuffling coverage within origin pattern and frequency (upper P 0.0542). For genus also preserve family (P 0.377). Clustering alone has weaker evidence than the origin contrast.

## Candidate sensitivity

The original private donor artifact 10058653212 could not be downloaded. No species-level merge with v26 is claimed. Use the v26 saved pool totals, retaining its donor and actual filler exclusions. Apply a fixed, training-free rule favouring the group with more candidates. Ties score as misses. Panel names inherit the v26 labels, including purge, for traceability. No regression is refitted here. There are no new independent islands.

For each group and island draw the candidate probability among documented species from Beta(S+0.5, known-S+0.5), with Beta(1,1) prior as an alternative. Multiply its odds by 0.25, 0.5, 1, 2 or 4 for undocumented species. Draw missing candidate counts conditionally from a binomial and add S. Simulations assume independent draws between islands and groups. They are illustrative scenarios, not evidence that missingness follows one mechanism. The two suffixes are introduced then native. Equal_rate instead plugs in S/known without uncertainty. The taxonomy audit does not identify the odds multipliers.

Under neutral odds, ALLMB mean correct is 7.37/11 (balanced accuracy 0.531) and 9.55/13 (0.714) for provisional MA. Always introduced scores 9 on each. Only 1.86% of core simulations beat that count. The expanded panel depends on provisional Ambon and Mindanao outcomes and regional origin assignments. No island has a guaranteed candidate ordering across all assignments of missing values.

## Reproduction

Use inputs.sha256 to verify the owner archive, [v26](../b3_coverage_v26/) tables and [WCVP](https://sftp.kew.org/pub/data-repositories/WCVP/wcvp.zip). From their common parent, put this folder at v27 and run audit.py, run.py and exact.py in order using Python, NumPy, pandas and SciPy. Private species and island rows remain local. Actions checks the aggregate score histograms, recomputes 10,000-draw summaries and sums the convolved null distributions in null.json to validate the permutation results.
