# B v193 — historical visitation acquisition and geography-matched functional divergence
2027-01-01 JST. Owner-side native roster and v192 sister/congener design retained.

## Historical acquisition (actual)
The v192 iNaturalist archipelagos job completed 72/72 field × region queries in 36 regions: 19,088 research-grade two-species visit annotation records. Recent and historical together: 7,973 exact-polygon claims, 2,100 distinct native island–plant–visitor links, 790 new relative to v191; 26 endemic species–island rows among additions. With the 87 Canary empirical additions retained, the total is 16,581 native links (123 islands), +743 from v192.1. The recent validation reproduces all 51 source rows and 47 unique added edges, using GEOS exact containment on the same GPKG R-tree rather than geopandas. No geographic projection or nearest matching.

## Primary: different single-island endemics
17,203 plants / 138 islands, same as v192; 128 plants / 524 observed links (19 islands). 19,585 candidate congener pairs within 1000 km; 32 with both observed guild profiles (16 with >=2, 7 with >=3 visitors per species-island). Six have both color and >=1 visitor, three have color and >=2 visitors (one genus). No fit passes global support criteria. The unit-balanced exploratory correlation between mean nonfocal guild FD and focal guild Hellinger distance is -0.691 (14 island-pair × genus units; 5 blocks); -0.796 at >=2 visitors (10 units). Same 26 v192.1 pairs: updated r=-0.699. Exact sample-size-two hypergeometric rarefaction gives r=-0.650; at sample-size-three only five units, r=+0.091. These are descriptive, no global inference. Equal-count availability-reference excess (mean focal distance minus nonfocal pool distance) -0.024 (two visitors), -0.021 (three); not evidence of an adaptation mechanism.
 
## Secondary benchmark: same island pair and genus, all native plants
Same v191 same-block + <=1000 km pair protocol. Match different-congener and same-species profiles on the exact island pair and genus; outcome is Hellinger distance difference. At >=2 visitors each, 77 units / 31 island pairs / 51 genera / 10 blocks. At >=3, 57 units / 22 island pairs / 41 genera / 9 blocks. Disjoint-range comparisons including an endemic have only one and zero matched units respectively; do not conflate the broad reference with endemic speciation.

At >=3 visitors, adjusted model (FD, nonfocal guild turnover, island distance, pool visitor richness, visitation-degree contrast and shared-study contrast) estimates per weighted SD of FD:
- congeneric absolute distance +0.0325; conspecific absolute distance -0.0336;
- congener-minus-conspecific excess +0.0661 (95% geographic-block clustered interval +0.0199 to +0.1123); 8/8 estimable leave-block-out fits positive, one omitted fit under supported sample requirement.
- Nonfocal guild turnover on conspecific distance +0.0698; excess -0.0543 (block interval crosses zero).
- Adding area, outer isolation, fragmentation, and climate heterogeneity: excess FD +0.0804 (block interval -0.0364 to +0.1972; genus interval +0.0278 to +0.1330); geography sensitivity therefore remains directional, not unequivocal. >=2 adjusted excess +0.0459 (block interval -0.0011 to +0.0929), 9/10 estimable left-block fits positive.

The matched reference distinguishes functional separation associated with plant species identity from ordinary island-to-island changes within a plant species. It is NOT causal evidence of reproductive isolation, speciation, magic traits, or the effect in strict endemics. Visitation annotations do not establish pollen transfer; observation counts are not interaction frequency. No A manuscript/main changes.

## Reproducibility
Private owner-side link rows, fixed flora, private key and coordinates are never committed. The owner-side scripts use the existing checkpoints. Public workflow replays only aggregate sufficient statistics, clustered CIs, exact slope differences, exclusion signs, source accounting and descriptive correlations. The main endemic carrier supports no adjusted global fit; the broad reference supports fitted contrasts.
