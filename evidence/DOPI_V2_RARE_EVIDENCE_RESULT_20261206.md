# DoPI v2 rare-profile evidence intake — completed 6 December 2026

[Protocol](DOPI_RARE_EVIDENCE_INTAKE_PROTOCOL_20261206.md) | [Complete aggregate](DOPI_V2_RARE_EVIDENCE_AGGREGATE_20261206.json) | [v1 results](DOPI_V1_RARE_EVIDENCE_RESULT_20261206.md). [Successful run 47633999795](https://github.com/zuizui0223/island/actions/runs/47633999795), v2 job 146032769724 and v1 job 146032770057, source commit `de1e342c9c8370803316b44a57ea529f4996ec3a`. The v2 file-content endpoint at Zenodo succeeded. Exact publisher CSV, DOI [10.5281/zenodo.22876365](https://doi.org/10.5281/zenodo.22876365), 384,896,230 bytes, MD5 `d1c76fc0fd4df6a6828550c5866e4af1`, SHA256 `b95d3084399ed2c0978af2485801108a27d14e843b9fed2611934ea582b745c8`. Both frozen project archives and fixtures passed. Output artifact 15980987448, 3,605-byte ZIP, GitHub-reported SHA256 `1f702ee255f1dad2666ad7379f2b28fdabfef5763228e7863cfd2297742ec03d`; complete aggregate parsed from successful stdout, not independently downloaded ZIP bytes.

## Actual intake and coverage

Read 676,900 rows (the publisher describes approximately 679,000; report actual parsed count rather than changing it). 532,935 exact-binomial source-cited species-pair rows; 200,374 unique admitted tuples. Record ID repeated on 148 additional rows, none missing. Class 1/2/3/4/unknown row counts 4,665/35,892/480,956/39/11,383; 421,822 have coordinates and year, 191,278 also declare both plant and pollinator survey scopes all.

| Roster / rarity | Reference plants | Cited plants | Cited profiles | Reference keys | Coordinate + year plants | Declared all/all plants |
|---|---:|---:|---:|---:|---:|---:|
| Original / all | 2,234 | 513 | 66 | 418 | 439 | 349 |
| Original / species-rare | 40 | 13 | 11 | 56 | 11 | 9 |
| Original / genus-rare | 69 | 17 | 14 | 61 | 15 | 11 |
| Concordant / all | 2,029 | 389 | 57 | 372 | 327 | 257 |
| Concordant / species-rare | 37 | 10 | 9 | 43 | 8 | 6 |
| Concordant / genus-rare | 60 | 11 | 10 | 44 | 9 | 6 |

| Roster / rarity | Class 1 direct | Class 2 pollen carriage | Class 3 circumstantial | Class 4 nonpollinating | Unresolved |
|---|---:|---:|---:|---:|---:|
| Original / all | 28 | 232 | 459 | 3 | 208 |
| Original / species-rare | 0 | 6 | 12 | 0 | 5 |
| Original / genus-rare | 0 | 7 | 16 | 0 | 5 |
| Concordant / all | 22 | 168 | 350 | 2 | 148 |
| Concordant / species-rare | 0 | 4 | 9 | 0 | 4 |
| Concordant / genus-rare | 0 | 4 | 10 | 0 | 4 |

Class counts are nonexclusive numbers of plants with at least one record in each native publisher class. None of the rare carriers has a matched class-1 record. This is not evidence that these species lack effective pollinators. Class-2 records may be pollen carriage without a recorded local visit.

## Numerical candidate support, not biological admission

The original positive-evidence reference-coordinate-year frame has 10,177 groups, 2,801 five-by-five candidates, 2,335 with a B plant and 404 distinct B plants. Four of 36 numerical candidate gates pass, all original roster: two reference-only, genus rarity reference-coordinate, genus rarity reference-coordinate-year.

| Frame, grouping = reference-coordinate-year | Matched groups | Reference keys | Matched plants | Plant genera | Plant-group rows | Rare plants | Rare profiles | Numerical gate |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| Original positive, species rarity | 29 | 18 | 96 | 81 | 152 | 9 | 7 | Fail |
| Original positive, genus rarity | 37 | 20 | 114 | 92 | 193 | 11 | 8 | Pass |
| Original all/all positive, species rarity | 17 | 10 | 70 | 65 | 100 | 8 | 7 | Fail |
| Original all/all positive, genus rarity | 25 | 12 | 92 | 81 | 141 | 10 | 8 | Fail |
| Concordant positive, either rarity | 14 | 11 | 46 | 40 | 63 | 6 | 5 | Fail |
| Concordant all/all positive, either rarity | 7 | 6 | 32 | 31 | 38 | 5 | 5 | Fail |

Direct class-1 all/all frames contain zero rare plants. The genus-rare original positive frame is the first source to pass a **numerical candidate** locality-year gate under the frozen rule, but only with heterogeneous documented survey scopes and evidence types. The stricter all/all 25 groups fall short of 30; the concordant subset remains inadequate. No effect fit, no complete-web certification, no direct functional calibration. DoPI is European and can overlap previously used data; v1/v2 are nested source histories, not independent replication.

## Follow-up completed and current next action

The [candidate source review](DOPI_CANDIDATE_SOURCE_REVIEW_RESULT_20261206.md) has now reproduced this intake, measured the set relationship and reviewed the recorded methods. The all/all 25 groups are confirmed to be a subset of the original 37; the difference is 12 groups and there are no all/all-only groups. This supersedes the earlier unverified assumption that subtraction alone identified the remaining groups.

The methods screen finds 35 DO and two PA groups; DO plus all/all has 23 groups and nine rare-profile carriers, below the unchanged 30-group/10-carrier minima. Original-paper protocols have not been adjudicated. An exact-source readback diagnostic finds overlapping DOI/year links and nearby source coordinates, so absence of exact coordinate equality is not proof of independent observations.

[Current work state](../docs/CURRENT_WORK_STATE.md) records the remaining original-study review and the selected-bibliography access boundary. No qualified additional groups are asserted, no ecological effect is fitted, and no protected identifiers or new trait/origin labels have been released.
