# Geonet global network rare-profile intake — completed 6 December 2026

[Protocol and source selection](GLOBAL_NETWORK_SOURCE_INTAKE_PROTOCOL_20261206.md) | [Complete 96-panel aggregate](GEONET_RARITY_INTAKE_AGGREGATE_20261206.json).

[Successful source run 47630628351](https://github.com/zuizui0223/island/actions/runs/47630628351), job 146022121565, source commit `cdb8f857f05e007a7fc9b3ee14f81fb16d138f74`. Publisher repository `joseblanuza/Geonet` pinned at `5c4494cd4b05caa596d79a2e77f60bdf1bc7a243` (Saunders et al. 2023, DOI 10.1111/geb.13643). Network-matrix manifest SHA256 `a6a56bc49c84686736b4fa973f54cd5c6d60ad8e19c2cb10e603b81b00399c38`; coordinate-table SHA256 `c42a803d24fceefb51882ffca2cfb120b7c1c0f8ce16aabad12031eb29621a84`. Both frozen project archives and synthetic fixtures passed. Anonymous artifact 15978529734, 2,707-byte ZIP, reported SHA256 `046a8c6b55b8c40cef96521dbc7e4a0f43077b3e6e1e58d1f2c01c601ae9577a`. Full JSON from successful stdout exactly matches the preceding computed JSON before the stale output-key check failed. ZIP bytes were not independently downloaded.

## Source intake and actual carrier support

All 101 matrices parsed and matched one-to-one with coordinates; 37 leading-token reference groups (as defined by the publisher), 19 networks at absolute latitude <=23.436 degrees. There were 15,196 positive matrix cells, 10,888 after the exact binomial and ambiguity filters; plant and visitor counts are within-matrix counts, not unique species across the database. Six networks failed the five-plant/five-visitor size threshold; 95 eligible networks remain. Of these, 43 contain at least one B trait carrier. No synonym guesses or morphospecies promotion.

| Scope / roster | Webs | Reference groups | Trait plants | Profiles | Plant-web rows | Rare plants (either definition) |
|---|---:|---:|---:|---:|---:|---:|
| Global / original | 43 | 24 | 66 | 27 | 134 | 2 |
| Global / concordant | 39 | 22 | 48 | 21 | 94 | 2 |
| Tropical latitude / original | 9 | 5 | 9 | 7 | 12 | 0 |
| Tropical latitude / concordant | 8 | 5 | 8 | 7 | 11 | 0 |
| Extratropical latitude / original | 34 | 19 | 57 | 24 | 122 | 2 |
| Extratropical latitude / concordant | 31 | 17 | 40 | 16 | 83 | 2 |

The two rare plants occur in three webs/two reference groups before matching. Exact degree matching leaves two rare plants in two webs/two groups. The original global graded-frequency comparison has only 12 webs, six groups, 28 plants and 42 plant-web rows; the concordant counterpart has nine webs, five groups, 18 plants and 22 rows. All 96 preregistered diagnostic slots fail unchanged support; **no biological coefficient or interval was calculated**. The failure is inadequate support, not a null effect or evidence against rare-profile distinctiveness. Tropical zero means no matched B-rare carriers in the admitted network matrices, not biological absence.

## Execution corrections and disposition

Thébault & Fontaine v2 failed retrieval with three HTTP 504 responses (run 47630041241); its source bytes and schema are unverified. Geonet run 47630431620 failed on a synthetic example using one-letter binomials; corrected fixture at `0d2b3ad` retained the exact-name rule. Run 47630531733 computed the full results but stopped at a stale `trait_support` receipt key; corrected the guard only, and the successful run reproduced the complete JSON exactly. No threshold or biological calculation changed in these fixes. No new traits, origin labels, source-rights decisions, or effective pollination estimates. This alternative global compilation did not resolve the rare-plant support gap. Its reference groups are not certified independent of EuPPollNet, and it should not be pooled as independent replication.

Prior European functional diagnostics remain as reported. Continue only with a distinct source acquisition capable of adding genuine rare-profile carriers; distinguish reference-level documented interactions from complete local webs. Do not force the functional bridge into the B manuscript's primary categorical coverage result.
