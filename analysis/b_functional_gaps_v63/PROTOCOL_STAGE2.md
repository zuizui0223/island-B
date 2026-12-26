# v63 protocol, stage 2: gaps at equal breadth (fixed after coverage counts, before any trait value was summarised)

Northern midlatitudes only. Regional native species (WCVP).

**Pools.** Continental WGSRPD level-3 areas; island areas are excluded by a list in the script. Candidate pools: (P5) native species of the five nearest continental areas, (P1) of the nearest one. Pool species found on the island stay in the pool.

**Support, checked without outcomes.** An island enters if it was usable in stage 1, its pool has 100+ scored species, and coverage of island and pool differs by a factor of at most 1.25. Needed: 100 islands and 20 spatial blocks. Order tried: S4-P5, S4-P1, S2-P5, S2-P1. The first that passes is primary; the rest are not used to replace it. If none passes, stop.

**Space.** log10 traits, standardised over all species in the pools. S4: first two principal axes. S2: the two traits.

**Draws.** 50 species without replacement. 100 island draws; 400 pool draws; each island draw is matched to the unused pool draw closest in convex-hull area, at most 10% apart. Islands with under 50 matched draws are dropped and counted.

**Outcomes**
1. *Gap share (primary):* share of the hull lying farther than sqrt(area/50) from every species, on 400 random points in the hull.
2. *Functional evenness (FEve):* unweighted, minimum spanning tree.
Breadth (hull area, unmatched) and the largest empty circle are descriptive.

**Nulls.** N1 random pool draws. N2 pool draws with the same composition as the island draw in five classes of documentation (number of trait records). N3 the same with five classes of range size (number of native areas); N3 is explanatory only.

**Estimate.** Island minus matched pool, islands weighted equally; 97.5% intervals, the wider of spatial-block and nearest-area bootstraps (4,000).

**Decision for gaps, required under both N1 and N2.** More gaps: at least +2 points and lower limit above 0. Fewer gaps: at most -2 points and upper limit below 0. Same: both intervals inside -2 to +2. Otherwise unresolved. Evenness is supporting evidence and cannot change this.

**Secondary.** Slope of the N2 gap contrast on log isolation and log area, adjusted for island coverage and four climate axes, 95% block-clustered interval.
