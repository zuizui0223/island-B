# B3 v30 | Dependence of the Bali contrast on mainland coverage

The non-Solanum signal is localized to one comparison. It does not provide independent replication of a general native advantage. WCVP status assignments for the Lesser Sunda Islands remain provisional. The mainland records are the GIFT 3.2 reconstruction from v29, not a verified copy of the earlier donor file.

## Method

Hold rare profiles, island occurrence, eligibility and tree mapping at the v29 definitions. Recompute membership and shared neighbours from scratch for each mainland subset. Candidate species are absent from the source list. A target needs at least one missing mainland neighbour and no shared one. Compare origin means in a common target and floral profile, then average cells equally. D is introduced minus native mean phylogenetic distance. Use 0.001 tree units as a numerical tie tolerance and NA when no valid comparison remains. Exclusions affect the compared island fillers after determining gaps. The leave-one-taxon analysis omits individual mapped mainland comparators and drops empty cells. It does not alter the regional flora. Tree panels are correlated.

## Results

| After excluding island Solanum | ALLMB | ALLOTB |
|---|---:|---:|
| Nearest 5 regions | −25.867 | −21.882 |
| Nearest 10 | −7.720 | −7.720 |
| Nearest 20 | NA | NA |
| Climate-selected 10 of 50 | NA | NA |

All 31 nonempty subsets of the nearest five yield negative contrasts. With seven regions Pilbara adds a shared neighbour, leaving only one comparison to Aldrovanda vesiculosa. Adding Malaya at rank 17 yields shared neighbours for the remaining target. The climate panel similarly lacks support, restored by omitting Thailand. Checking the two Malayan regions and Thailand for WCVP conflicts, or requiring positive WCVP native support there, retains both NA results. Subsets are overlapping sensitivity scenarios.

In the nearest five, excluding either Mallotus paniculatus or Plantago major alongside island Solanum reduces the remaining difference to a numerical tie. Without Solanum the pair recurs in two of three cells. Counting each profile and its union of comparators once gives −34.940 on ALLMB. Restricting all three filler traits to high evidence quality leaves no comparison. Ignoring the pairing issue and retaining island Solanum yields −51.811, which includes the separate Solanum torvum signal.

The broad radial category groups distinct structures. [Flora of China](https://www.efloras.org/florataxon.aspx?flora_id=2&taxon_id=119552) describes apetalous male flowers of Mallotus. The [species description](https://www.efloras.org/florataxon.aspx?flora_id=2&taxon_id=200012592) describes a calyx and numerous stamens. [Flora of New Zealand](https://floraseries.landcareresearch.co.nz/taxa/776e51b7-76f8-4fcf-9056-545db0f0db95) records a corolla tube in Plantago major. This comparison is about the existing categories and cannot establish pollination equivalence.

## Replay

Use the v29 owner environment and its tree caches, candidate list inventory, chapter 1 archive and v28 ledger. From the parent run python v30/start.py, load.py, run.py, audit.py, pack.py, check.py in that directory order with the v30/ prefix on each script. All 27 lists for 26 regions were retrieved. audit.py is a separate local sensitivity run. GitHub Actions independently scores the aggregate summaries for the main analysis and checks the v29 reference contrasts, donor subsets and taxon omissions. No raw flora or species-by-island rows are included.
