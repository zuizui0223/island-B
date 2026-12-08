# DoPI v2 candidate source review — 6 December 2026

**The 37 frozen candidate groups were reproduced and their recorded methods and scopes audited. Of these, 35 use direct observation and two pollen analysis. Direct observation plus declared all/all survey scope retains 23 groups and nine rare-profile carriers, below the unchanged minima of 30 groups and ten rare carriers.** The original direct-observation panel passes the numerical screen with heterogeneous visitor scopes; this does not establish comparable complete local networks. No ecological effect was estimated.

[Protocol and dated corrections](DOPI_CANDIDATE_SOURCE_REVIEW_PROTOCOL_20261206.md) | [Verified complete anonymous aggregate](DOPI_CANDIDATE_SOURCE_REVIEW_AGGREGATE_20261206.json) | [Preceding v2 intake](DOPI_V2_RARE_EVIDENCE_RESULT_20261206.md).

## 1. Authenticated execution and recovery

[Source run 47644471035](https://github.com/zuizui0223/island/actions/runs/47644471035) completed success, job 146066104772, [commit ddc1e6e](https://github.com/zuizui0223/island/commit/ddc1e6eb6cd46a2ffc8e3e17204563110c59f85b). Both frozen project archives and the protected 2,234-species/2,029-concordant-species input checks passed.

The original Zenodo file-content route, alternate download route and subsequent 1 MiB range probe returned HTTP 504 without source bytes. The [range diagnostic](https://github.com/zuizui0223/island/actions/runs/47643919478) was independently verified; acquisition and analysis failures were not converted into ecological zeros.

The successful recovery used GloBI's complete **unmodified raw-source archive**, not its processed interaction export. GloBI provenance linked the exact Zenodo v2 CSV URL to the original MD5. The source archive was 11,527,489 bytes, SHA256 `f6c19ac69c0c0d4e78fe81bf333d161d45bad430b49a7895602f43a709d99b65`; member `data/d1/c7/d1c76fc0fd4df6a6828550c5866e4af1` matched the original 384,896,230 bytes, MD5 `d1c76fc0fd4df6a6828550c5866e4af1` and SHA256 `b95d3084399ed2c0978af2485801108a27d14e843b9fed2611934ea582b745c8`.

The anonymous result artifact 15985343006 was independently downloaded: 3,833 bytes, ZIP SHA256 `3aa2f5e1ef88df1f71eba5aafdc71507c6971bfa49a59e1f658d3b0581f00d32`; sole JSON member SHA256 `4a7416e09b27d95fb679335bdfbc60eed12bd4c988c7dfa0d45a711d2177d74c`. ZIP CRC passed and its parsed object equals successful stdout exactly. The 1,107-byte acquisition receipt artifact 15985880711 was independently verified against ZIP SHA256 `e915183f30d897a83ae9d0b3142d4e3098445c70eabcf8ce7378301f81985280`.

A reusable **public publisher-only** cache is available as artifact 15985138669, ZIP SHA256 `fa047b8e0d6a36bdcf7c04fe9d1ad6511aac4b2b3b76604dd9c5c35117d51e64`, 14,346,712 bytes, currently expiring 6 March 2027. It contains no project inputs or selected records. Future protected work can verify and reuse this cache.

The replay again read 676,900 rows, 532,935 strict cited rows and 200,374 unique tuples. All eight shared positive/all-all × original/concordant × species/genus-rarity panels exactly equal the preceding v2 intake across every summary field. The full-cohort digest is preserved in the anonymous aggregate.

## 2. What the 37 groups contain

A group is a reference-key × exact numeric coordinate × observation-year combination. It has not been adjudicated as one independent, complete or temporally simultaneous field survey.

The publisher's official [Datasheet Notes](https://www.sussex.ac.uk/lifesci/ebe/dopi/example_data/dopi_example_dataset.zip), Table 1 row G, defines DO as direct observation and PA as pollen analysis. The initial parser recognized only long English labels; exact DO/PA code support was corrected before these metadata results were inspected. Unknown or compound codes were not inferred and the frozen support criteria did not change.

The whole public file contains DO 631,088 rows, PA 41,158, missing 4,646 and unresolved PP eight, totaling 676,900. Within the fixed cohort, 35 groups have DO and two PA; no group mixes method classes and none has missing method. PP is absent from the selected cohort. Methodology and pollination-evidence class remain distinct: direct flower observation does not demonstrate pollen transfer or seed production. Across the 37 groups, class 2 occurs in five and class 3 in 34, nonexclusively; class 1 is absent in this fixed cohort.

**The set relationship is now measured:** all/all has 25 matched groups, all 25 belong to the original 37, 12 belong only to the original positive set, and zero occur only in all/all. The earlier proposed subtraction of 37 and 25 was not a set verification; this run supplies that verification.

Twenty-five groups have all admitted positive records labeled all/all; 26 have at least one such record. Eleven contain plant-all/visitor-group scope and one has blank scope, with one group mixing scope combinations. DO plus whole-group all/all gives 23 groups. Row-filtered and whole-group all/all variants produce identical matched support in every tested roster and rarity definition.

Twenty-nine groups have some month metadata, 27 have more than one recorded month, and nine have at least one missing month. These are nonexclusive indicators. Pooling within an observation year therefore does not by itself define one contemporaneous network.

## 3. Fixed numerical support

The table uses the **original genus-defined rare profiles** (represented by at most two genera in the original reference), not threatened-species status. Rarity is never recalculated after filtering. All links and exact observed-degree strata are recomputed within each declared frame; reference-key counts are not proven independent studies.

| Roster | Frame | Matched groups | Reference keys | Plants | Plant genera | Plant-group rows | Rare carriers | Rare profiles | Numerical screen |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| original | All admitted positive evidence | 37 | 20 | 114 | 92 | 193 | 11 | 8 | Pass |
| original | Declared all/all | 25 | 12 | 92 | 81 | 141 | 10 | 8 | Fail |
| original | Direct observation (DO) | 35 | 19 | 90 | 71 | 153 | 10 | 8 | Pass |
| original | DO and declared all/all | 23 | 11 | 65 | 56 | 101 | 9 | 7 | Fail |
| concordant | DO and declared all/all | 6 | 5 | 21 | 20 | 25 | 4 | 4 | Fail |

The original DO/all-all panel fails exactly two frozen minima: **23 < 30 groups and 9 < 10 rare carriers**. Its remaining reported count minima pass. Merely reaching 30 groups would still leave rare-carrier and original-protocol requirements to satisfy. The concordant DO panel has 13 groups and its DO/all-all panel six; these do not provide robust sufficient support.

Only two of the 24 panels pass the numerical screen: original genus-rarity positive evidence and original genus-rarity DO. No matched groups in any panel arise outside the original 37. Species-rarity and all concordant screens fail. All adverse panels remain in the aggregate. No thresholds were relaxed, and numerical passage was not treated as sampling-unit admission.

## 4. EuPPollNet readback and empty-join diagnosis

The complete pinned EuPPollNet v1.3.0 inputs were authenticated. Its shared intake retained 553,291 qualified visit rows and 1,406 literal study-network-year-coordinate units. Among the 37 DoPI candidates, **nine groups/four reference keys share an exact DOI**, with no DOI mapping to multiple study IDs. **Zero groups share the exact DOI, numeric coordinates and event year after intake.**

Consequently, the exact-key link-overlap, subset, equality and rare-degree fields are zero because the preceding join is empty. This is not evidence of absent source/link overlap or independent replication. Link equality, if observed, would concern eligible filtered links, and a rare-degree comparison in a corresponding unit would not by itself prove preservation of the particular DoPI rare carriers.

The bounded diagnostic was fixed in [protocol commit fcf8f7a](https://github.com/zuizui0223/island-B/commit/fcf8f7a11c280c5ddeab66e32e362b9a1ad4b34e) after seeing the initial empty join, then executed at [source commit bb57475](https://github.com/zuizui0223/island/commit/bb57475dedbd1a733c0ba8791fd22fc9d7cc0117), [successful run 47645519680](https://github.com/zuizui0223/island/actions/runs/47645519680), job 146069435726. It reused the authenticated publisher cache and reverified all original CSV pins, with no new DoPI upstream request. [Complete diagnostic receipt](DOPI_EUPPOLLNET_READBACK_DIAGNOSTIC_20261206.json).

| Diagnostic among nine DOI-linked candidate groups | Raw source | Eligible source units |
|---|---:|---:|
| Associated study has source records/units | 9 | 9 |
| Same parsed event year exists | 7 | 7 |
| Exact numeric coordinates exist in any year | 0 | 0 |
| Exact coordinates and event year exist | 0 | 0 |
| Exact raw key lost through eligibility filtering | — | 0 |

All nine have valid raw coordinates and no unparsed source event-year values were found in these associated studies. Two groups lack the same event year. For the other seven, the closest eligible same-DOI/year unit is **within 10 m for one group and >10–100 m for six**; no exact-zero distance occurs. These are fixed-bin group counts, not released individual locations or a new matching rule.

Within the same DOI/year regardless of location, all seven have at least one shared link with a single eligible unit; for one group, its entire DoPI positive link set is contained in one such unit. Links were not pooled across units. The nearest-distance unit and the unit sharing/containing links need not be the same, so these two diagnostics do not establish one verified site correspondence.

**The empty exact join is not caused by the shared eligibility filter or an unparsed year in this linked subset. Numeric coordinates differ; two candidates also lack a corresponding event year.** Nearby plots and different coordinate precision remain possible explanations that require original-source evidence. The observed source/link overlap rules out interpreting the earlier zero as proof of independent observations. No approximate matches were promoted.

Diagnostic artifact 15986310196 was independently downloaded and checked: 4,572 bytes, ZIP SHA256 `cd33c39687f4d3a734aaee51060c0150b1eb013cc77af47b3bb581db11f44a54`, JSON SHA256 `a74a6c75d45460d24008621cf59fb88324c5fe5e7f2a54d7d650d231b0e374b3`; CRC and sole-member checks passed. It equals successful stdout. Removing only the added diagnostic object gives exactly the original result object, including every metadata count, all 24 support panels and all exact-readback fields. This equality was asserted both in the source job and independently after download.

## 5. Decision and remaining source adjudication

The methods screen is complete. The present metadata do not establish an admissible, adequately supported set of comparable complete local visitation networks. The 35-group DO frame remains a source-review lead with heterogeneous visitor scope; the more homogeneous 23-group DO/all-all frame falls below the frozen support minima. The data do not establish either the presence or absence of a biological rare-profile effect.

Original candidate-study sampling protocols reviewed: **0**. Complete local webs validated: **false**. Biological effects estimated: **0**. New trait/origin labels: **0**. Protected identifiers exported: **false**.

The next substantive stage is original-study adjudication of sampling unit and period, visitor scope, coverage of the plant background, effort and duplicate-source relationships. The 20 selected reference keys and their candidate group associations remain in the original source custody under the existing [data boundary](../README.md#relationship-to-the-other-repositories). The owner-private review queue has not been generated or used. A private authorized review context, or an explicit narrowly scoped change in the selected-bibliography access boundary, is needed before that source-level review can be completed. Keep both PRs draft and unmerged.
