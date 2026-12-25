# v48: does the tropical excess survive better documentation?
Protocol commit 0833c91baa9867f92df37988b7bc87235075974c precedes new results. Frozen v47 archive/geometry/848 islands and identical permutations; full tropical residual 4.477659 reproduced. Original protected input verified by SHA256. Regional aggregate only; no island species or records exported.

| Tropical subset | Islands | Blocks | First donors | Residual (pp) | 95% interval |
|---|---:|---:|---:|---:|---:|
| All |106|42|36|4.48|2.29,6.66|
| Both high (primary) |28|10|8|3.95|-0.18,8.09|
| Complement |78|35|33|4.67|2.10,7.23|
| Trait coverage high |53|26|23|5.39|2.39,8.39|
| Origin documentation high |53|22|19|3.48|0.39,6.57|
| Mainland coverage high |53|24|18|6.34|3.34,9.35|
| Richer recorded roster |53|28|27|3.74|1.18,6.30|

The primary gate is INCONCLUSIVE: only 28 islands, eight first-source clusters, below frozen 30/10/10, and interval overlaps zero and extends outside +/-2 pp. Separate high halves retain positive excess, but do not prove true flora completeness or rule out observer/source bias; high halves overlap and are not independent replications. Trait coverage is low in absolute terms: tropical median 5.16% (range 1.11–8.80%), high joint subset median 6.58%, candidate mainland median 2.01% overall (0.80–2.99%). These fractions are coverage by the fixed complete 3-axis reference, not missing-data rates of all traits. All eligible archived donor list downloads succeeded, which is retrieval rather than inventory completeness. Origin resolution overall median 31.63%; primary median 47.05%. There is no independent inventory size or sampling effort measure in this archive. Joint adjusted documentation slopes all overlap zero (see SLOPES.csv); not proof of no bias. Top-quartile joint n=8 and joint-plus-donor n=6, not interpretable as a reliable gate.

Do not infer that the effect disappeared; magnitude remains similar but precision and sampling documentation are insufficient. No stage-2 biological predictor fit, per frozen protocol. Next evidence should independently validate actual listed island native flora and improve trait coverage, not relax the gate post hoc. v46 manuscript unchanged.

Owner-local: use v47 prepare.py to reconstruct frozen pickle, then run:
```sh
python analysis/b_coverage_v48/run.py --private-pickle /owner/private/v47.pkl --archive /owner/private/original.zip --output /owner/private/v48
```
Create output directory first. CI executes the v47 synthetic null fixture via v48 and validates aggregate digest, identities, subset accounting and decision. Biological calculation is owner-local; CI does not retrieve protected data.
