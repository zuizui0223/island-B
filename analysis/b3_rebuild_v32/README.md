# B3 v32 | Rebuilding the tropical floral neighbourhood graph

The reconstructed graph provides no consistent winner by origin. Its estimates are exploratory and depend on provisional structural codes. The analysis is conditional on observed occurrence, trait coverage, mainland reconstruction and tree mapping.

## What ran where

The owner stage uses v29 input caches and the v31 coding sheet. Run prepare.py, assign.py, run.py and pack.py in sequence from the parent using python v32/FILE.py. Optional source.py inventories family descriptions. Use Python 3.12, pandas and numpy. The GitHub Actions stage runs score.py on two aggregate tables. It identifies rare targets and builds every directed one-step edge from integer-coded profile vectors, species counts and genus counts. It then computes island-weighted means, ties, permutation probabilities and stress summaries. Raw source reconstruction, island matching, distances and sign enumeration remain local. The artifact has graphs.csv, origin.csv and stress.txt.

## Construction

The six axes are original colour, form, symmetry, differentiated petal state, corolla fusion and display unit. Fused includes short basal union. The primary model distinguishes petals, no petals and undifferentiated tepals. The latter two have a structurally inapplicable corolla. Separate axes can therefore count two differences for one transition. Joint merges these axes. Five removes the original form. Short splits shallow or open fused flowers from other tubes using depth and form proxies. Detail separates solitary or few-flowered, axial and clustered displays.

These working labels are not 2,214 species-level determinations. The petal and corolla combination comes from 30 v31 review codes and 2,184 taxonomic proxies. The family and genus rules are explicit in assign.py. The supplementary [DELTA family descriptions](https://www.delta-intkey.com/angio/) have historical family boundaries and variable character states, so the keyword inventory cannot validate individual species. The uncertain flag marks 233 especially ambiguous assignments. Other proxy assignments can also be wrong. The original depth field alone cannot identify the organ forming a tube.

Display assignment uses 998 original ledger calls, 450 taxonomic inferences, 38 v31 reviews and four targeted revisions ([Morinda](https://www.nparks.gov.sg/florafaunaweb/flora/3/0/3033), [Mitracarpus](https://www.burundiflora.com/speciesdata/genus.php?genus_id=2020), [Lysimachia](https://dlnr.hawaii.gov/ecosystems/rare-plants/species/lysimachia-iniki/) and [Stylosanthes](https://www.tropicalforages.info/text/entities/stylosanthes_viscosa.htm)). Structural heads, brushes and cyathia are differentiated from ordinary displays. The remaining 724 unresolved displays default to ordinary in six and axial in detail. Resolved removes unresolved displays and flagged structures, then rebuilds the graph. It still contains taxonomic inferences. Sixty-four stress runs alter half the uncertain petal-bearing genera and draw unresolved display units from family frequencies with a global fallback below five records. These are perturbations, not posterior samples.

## Comparison

The global rarity cutoff is at most two genera per profile. A target needs missing mainland neighbours and no shared neighbour within one mismatch. Both origins must contribute island-only fillers of the same profile within one island and target. Distances are averaged to the same mapped mainland neighbours. Average introduced minus native means within cells, then weight cells equally within each island and islands equally. The tolerance for a numerical tie is 0.001. A missing comparison has no estimate. Explicit uses archived island tags, while regional adds WCVP status when unambiguous. Regional ranges do not certify local naturalization.

Components link islands sharing any filler or mapped donor species, mainland region or spatial block, transitively. Under symmetric component signs, enumerate all flips of the island sums by component. The two-sided tail includes equality. With four components the smallest attainable two-sided probability is 0.125. The two trees are correlated.

## Results

The original 102 profiles, 37 targets and 345 directed edges become 258, 149 and 952. Qualifying island-target gaps increase from 1,448 to 6,409. These counts change with dimensionality and do not show a biological increase. Across 36 cells and 18 islands, eight favour each origin and two tie. Mean D is +3.265 on ALLMB and +2.290 on ALLOTB, with p of 0.750 and 0.875. Explicit tags leave four islands. Removing tomato cells gives 14 islands and p of 0.250 and 0.375. Excluding uncertain assignments and unresolved displays gives 13 islands and D of −11.55 and −9.92. Stress means are positive in 11 of 64 runs per tree.

Bali has no primary match. Coding Leea basal attachment as a fused corolla instead of treating it as functionally free yields a native-farther contrast. Cebu favours introduced fillers under regional coding. Neither is independent evidence of a general origin effect. Flower visitor responses were not measured.
