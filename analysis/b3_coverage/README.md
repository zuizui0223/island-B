# B3 tropical origin contrasts with expanded coverage

20 December 2026. Exploratory follow-up to b3_joint. Positive differences indicate longer phylogenetic paths from introduced fillers to unrecorded mainland neighbours than from native fillers. Comparisons match island, rare target and filler colour, form and symmetry. A missing record does not establish local loss.

## Outcome

ALLMB links 226/249 candidate fillers and 378/402 mainland species, up from 155 and 238 by direct WP labels. The added Jamaica comparison links to existing blocks through a repeated filler. Under local screening 12 islands yield 7 positive blocks but only two connected components. Equal-block difference +64.90, conditional expectation +10.48, scaled absolute p = 0.0625 (ALLOTB 0.125). The old proxy and expanded panels differ in both tree and eligibility. Distance magnitudes across trees should not be compared as changes in biology.

Enumerating maximum sets of whole blocks with no filler species shared between blocks raises the maximum from three to four. Both expanded sets contain five islands. The four block means are positive in each. ALLMB scaled absolute p ranges from 0.053 to 0.074 and ALLOTB from 0.080 to 0.105. These overlapping subsets are sensitivity checks. With WCVP corroboration required for natives, Java drops out, the maximum returns to three, and full-panel p is 0.094 or 0.172. Regional-only additions and complete mainland matching also weaken support. No robust two-sided evidence of an origin effect. Shared mainland species, traits, history and unmodelled spatial structure may still cause dependence.

## Inputs and rules

- [Kew WCVP](https://sftp.kew.org/pub/data-repositories/WCVP/wcvp.zip), files dated 2026-06-04, SHA256 d32ea2b3a85e489b14e83bcc9eae7274532e1d113753f7be290d4b2dfde573fa. Retain species names mapping to one accepted ID and unambiguous current, non-doubtful level-3 statuses. With ALLMB, of 498 unresolved island × filler records, 129 map to introduced and 43 to native regions. Only five introduced and one native addition pass the restricted geography filter before rematching. Regional statuses cannot establish island-level establishment.
- [Smith & Brown 2018](https://doi.org/10.1002/ajb2.1019), [release v0.1](https://github.com/FePhyFoFum/big_seed_plant_trees/releases/download/v0.1/v0.1.zip), SHA256 286d15e1ee13ea65998827f883fb642aa67f6976bd7d43c5646a81addcbdaf1e. ALLMB and ALLOTB include taxonomic placements and share inputs. Direct binomials take priority, then one uniquely mapped synonym tip. No genus imputation on these trees. The optional multi check averages multiple synonym tips per unmatched species with equal weight per species. This restores the second Jamaican mainland comparator.
- coverage.json rows give tree tips, all study species, direct and linked counts, then total/direct/linked for fillers and mainland species respectively, then total and represented gaps.
- Old uses tagged records and strict GloNAF additions. Clean removes disagreements with WCVP and native labels contradicted by strict GloNAF. Local adds WCVP candidates only in JAM, REU, MAU and NUE, a conservative geographic screening choice. Native additionally requires WCVP native corroboration. Regional allows all level-3 additions including archipelagos. Retain keeps conflicting legacy labels. Dual requires agreement. Tag uses original labels. Pure requires direct filler labels. Full requires all mainland comparators. Exclusions are rematched.
- Average within status, cells within islands, islands within blocks, then blocks equally. Reuse one label per species across islands while fixing mixed-status species at observed local labels. Enumerate all assignments preserving within-cell counts. For each configuration centre each block at its own null mean. Rank sum of centred block contrasts divided by their Euclidean norm, with zero for a zero vector. Report inclusive upper and absolute tails alongside unscaled centred means and positive-block counts. Conditional exchangeability is assumed. Scores stored at 1e-8 resolution with tail checks. No multiplicity adjustment.

## Reproduction

GitHub Actions runs check.py on aggregate.json and coverage.json. Private preparation requires the v16 inputs red_private.pkl, matches_private.csv, proxy_private.csv and trees/data/GBOTB.extended.WP.rda. Copy this directory to v19, put wcvp.zip and the two extracted .tre files there, then from its parent run python v19/cross.py, python v19/build.py, python v19/test.py and python v19/check.py. Optional local sensitivity runs aliases.py, extra.py and check_alias.py in order from the same parent. Python 3.12, pandas and NumPy. No original records distributed.

|panel|islands|blocks|components|observed|expected|N|P upper scaled|P abs scaled|P upper mean|P abs mean|P signs ≥ observed|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|WP/old|5|4|3|39.639|0.4018|24|0.083333|0.166667|0.166667|0.250000|0.166667|
|WP/local|5|4|3|40.2818|1.8465|24|0.083333|0.166667|0.166667|0.250000|0.166667|
|ALLMB/old|11|6|2|40.7592|5.9047|256|0.054688|0.054688|0.023438|0.167969|0.035156|
|ALLMB/local|12|7|2|64.9049|10.4757|96|0.052083|0.062500|0.062500|0.166667|0.125000|
|ALLMB/clean|11|6|2|49.5527|10.8278|96|0.052083|0.052083|0.062500|0.187500|0.125000|
|ALLMB/regional|13|8|3|57.9201|27.9813|256|0.164062|0.273438|0.164062|0.273438|0.289062|
|ALLMB/dual|9|4|2|17.5231|-0.5254|128|0.046875|0.093750|0.054688|0.109375|0.078125|
|ALLMB/full|11|6|2|50.6939|13.1025|96|0.114583|0.114583|0.125000|0.250000|0.125000|
|ALLMB/retain|12|7|2|57.3676|6.2559|256|0.023438|0.027344|0.023438|0.101562|0.035156|
|ALLMB/tag|9|4|2|13.9508|-4.3594|64|0.046875|0.093750|0.031250|0.062500|0.031250|
|ALLMB/native|11|6|2|50.841|2.0433|64|0.046875|0.093750|0.046875|0.109375|0.093750|
|ALLMB/noJava|11|6|2|50.841|2.0433|64|0.046875|0.093750|0.046875|0.109375|0.093750|
|ALLMB/noHAW|6|5|4|85.1838|2.2173|256|0.042969|0.074219|0.046875|0.078125|0.093750|
|ALLMB/regional_native|12|7|3|44.8676|5.1842|256|0.093750|0.152344|0.089844|0.167969|0.183594|
|ALLMB/pure|11|7|3|67.739|8.7971|96|0.052083|0.052083|0.062500|0.104167|0.125000|
|ALLOTB/old|11|6|2|34.6235|5.143|256|0.109375|0.109375|0.101562|0.250000|0.035156|
|ALLOTB/local|12|7|2|59.2777|9.8343|96|0.104167|0.125000|0.104167|0.208333|0.125000|
|ALLOTB/clean|11|6|2|42.9901|10.0807|96|0.093750|0.093750|0.104167|0.270833|0.125000|
|ALLOTB/regional|13|8|3|52.9964|26.3049|256|0.179688|0.320312|0.179688|0.347656|0.289062|
|ALLOTB/dual|9|4|2|11.3866|-0.5254|128|0.148438|0.296875|0.179688|0.359375|0.312500|
|ALLOTB/full|11|6|2|44.1289|12.3542|96|0.114583|0.114583|0.125000|0.291667|0.125000|
|ALLOTB/retain|12|7|2|52.1063|5.602|256|0.101562|0.117188|0.085938|0.164062|0.035156|
|ALLOTB/tag|9|4|2|7.6402|-4.5555|64|0.234375|0.468750|0.234375|0.468750|0.093750|
|ALLOTB/native|11|6|2|46.5063|2.0384|64|0.109375|0.171875|0.140625|0.203125|0.093750|
|ALLOTB/noJava|11|6|2|46.5063|2.0384|64|0.109375|0.171875|0.140625|0.203125|0.093750|
|ALLOTB/noHAW|6|5|4|77.3059|2.2114|256|0.074219|0.105469|0.078125|0.109375|0.078125|
|ALLOTB/regional_native|12|7|3|41.1521|5.18|256|0.117188|0.207031|0.121094|0.230469|0.183594|
|ALLOTB/pure|11|7|3|58.3797|8.1557|96|0.104167|0.125000|0.104167|0.187500|0.125000|
|proxy/old_disjoint1|4|3|3|68.4403|0.0|240|0.054167|0.070833|0.041667|0.141667|0.150000|
|proxy/old_disjoint2|4|3|3|71.1882|0.0|160|0.081250|0.131250|0.062500|0.162500|0.225000|
|proxy/old_disjoint3|3|3|3|60.5264|0.0|540|0.066667|0.066667|0.037037|0.237037|0.100000|
|proxy/old_disjoint4|3|3|3|63.2743|0.0|360|0.100000|0.100000|0.055556|0.255556|0.150000|
|ALLMB/native_disjoint1|4|3|3|77.6462|0.0|128|0.046875|0.109375|0.046875|0.132812|0.187500|
|ALLMB/native_disjoint2|4|3|3|78.8054|-0.0|64|0.093750|0.156250|0.093750|0.156250|0.187500|
|ALLMB/local_disjoint1|5|4|4|95.5567|0.0|512|0.021484|0.052734|0.023438|0.066406|0.093750|
|ALLMB/local_disjoint2|5|4|4|96.4261|0.0|256|0.042969|0.074219|0.046875|0.078125|0.093750|
|ALLOTB/native_disjoint1|4|3|3|68.9475|0.0|128|0.078125|0.164062|0.093750|0.195312|0.156250|
|ALLOTB/native_disjoint2|4|3|3|70.1263|0.0|64|0.156250|0.218750|0.156250|0.218750|0.156250|
|ALLOTB/local_disjoint1|5|4|4|85.6872|0.0|512|0.037109|0.080078|0.046875|0.099609|0.078125|
|ALLOTB/local_disjoint2|5|4|4|86.5713|-0.0|256|0.074219|0.105469|0.078125|0.109375|0.078125|

WP filler coverage 159/249 (63.9%), mainland 245/402 (60.9%)

ALLMB filler coverage 226/249 (90.8%), mainland 378/402 (94.0%)

ALLOTB filler coverage 224/249 (90.0%), mainland 374/402 (93.0%)


## Additional local synonym sensitivity

|panel|islands|blocks|components|observed|expected|N|P upper scaled|P abs scaled|P upper mean|P abs mean|P signs ≥ observed|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|ALLMBmulti/full|12|7|2|59.7332|11.2307|96|0.114583|0.114583|0.125000|0.229167|0.125000|
|ALLMBmulti/full_disjoint1|5|4|4|85.975|0.0|512|0.021484|0.052734|0.023438|0.066406|0.093750|
|ALLMBmulti/full_disjoint2|5|4|4|86.8444|0.0|256|0.042969|0.074219|0.046875|0.078125|0.093750|
|ALLMBmulti/local|12|7|2|59.4296|10.4757|96|0.052083|0.052083|0.062500|0.166667|0.125000|
|ALLMBmulti/local_disjoint1|5|4|4|85.975|0.0|512|0.021484|0.052734|0.023438|0.066406|0.093750|
|ALLMBmulti/local_disjoint2|5|4|4|86.8444|0.0|256|0.042969|0.074219|0.046875|0.078125|0.093750|
|ALLOTBmulti/full|12|7|2|54.106|10.5893|96|0.114583|0.135417|0.125000|0.229167|0.125000|
|ALLOTBmulti/full_disjoint1|5|4|4|76.1055|0.0|512|0.037109|0.076172|0.046875|0.099609|0.078125|
|ALLOTBmulti/full_disjoint2|5|4|4|76.9896|-0.0|256|0.074219|0.105469|0.078125|0.109375|0.078125|
|ALLOTBmulti/local|12|7|2|53.8024|9.8343|96|0.093750|0.114583|0.104167|0.208333|0.125000|
|ALLOTBmulti/local_disjoint1|5|4|4|76.1055|0.0|512|0.037109|0.076172|0.046875|0.099609|0.078125|
|ALLOTBmulti/local_disjoint2|5|4|4|76.9896|-0.0|256|0.074219|0.105469|0.078125|0.109375|0.078125|

WP filler coverage 159/249 (63.9%), mainland 245/402 (60.9%)

ALLMB filler coverage 226/249 (90.8%), mainland 378/402 (94.0%)

ALLOTB filler coverage 224/249 (90.0%), mainland 374/402 (93.0%)
