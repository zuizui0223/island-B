# Native trait completion opportunity and DCSR full-source access — results (2026-12-02)

Protocol: NATIVE_TRAIT_GAP_DCSR_FULL_PROTOCOL_20261202.md (commit 2d04a8f25fc6b65919616e40e14d02cd9df98ffd). Source island branch commit 6a762cc7c165dff54a024bc40ad99b134d4ec074; [run 46867375341](https://github.com/zuizui0223/island/actions/runs/46867375341), success. Both archives downloaded, ZIP CRC and advertised SHA256 independently verified.

| Artifact | ID | ZIP SHA256 | JSON SHA256 |
|---|---|---|---|
| native trait gap |15596856473|a083fe6d5f21cda39f2aa54d78180c326b2632121f01bb30c827e53c5539874e|3b178d653837991f23a0f0a861a29babfff85c058dd8a92a89c97701612443ac|
| DCSR full schema |15596193448|f6eaf493b80a4fd235fc1223d960ac694b6ac8e3f1df97e1dfc790515886d51c|69c689f4aa5e68531b9af5b7e6e02556633621fd51cdd07689cdd1988589e7c9|

## Hawaiian species-direct gaps

Counts are island × species rows, except unique species-axis acquisition cells and unique accepted names. Same six mapped islands and original 2234 complete Direct species. No roster, status or trait added.

| Scope | Restrict to original full flora | Rows | Unique names | 0 usable axes | 1 | 2 | 3 |
|---|---|---:|---:|---:|---:|---:|---:|
| Single-island endemic | no |495|495|293|168|32|2|
| Single-island endemic | yes |439|439|237|168|32|2|
| Archipelago native present, inclusive | no |2401|990|1436|717|212|36|
| Archipelago native present, inclusive | yes |2125|902|1204|686|200|35|
| Naturalized | no |4051|1425|1056|1502|1163|330|
| Naturalized | yes |3306|1206|763|1272|986|285|

| Scope | Original full flora only | Complete all names missing at most | Unique additional cells | Median genera | Islands with >=15 genera |
|---|---|---:|---:|---:|---:|
| Single-island endemic | yes |0|0|0|0/6|
| Single-island endemic | yes |1|32|4.5|0/6|
| Single-island endemic | yes |2|368|16.5|4/6|
| Single-island endemic | yes |3|1079|28|4/6|
| Inclusive native-present | yes |0|0|6|0/6|
| Inclusive native-present | yes |1|76|33|6/6|
| Inclusive native-present | yes |2|696|106|6/6|
| Inclusive native-present | yes |3|2211|194.5|6/6|
| Inclusive native-present | no |1|78|35|6/6|

For original-full-flora inclusive native-present, missing-one acquisition comprises form 49, symmetry 18, primary colour 9 unique cells; 87 unique complete names hypothetically (11 already complete + 76). Strict endemic missing-one: form 26 and symmetry 6, insufficient for any n15 island. Strict missing-at-most-two: form 192, symmetry 81, colour 95, 368 cells in total, 202 complete unique names hypothetically. Upper bounds assume every missing cell receives valid single-state species-direct evidence; unresolved/multistate remain missing under frozen contract. These are not newly eligible literal-native islands, independent replication, acquired traits, or empirical effects. Inclusive archipelago native present does not establish literal island-native status. Next acquisition should prioritize existing one-axis gaps, source-supported species-level records, not imputed genus states.

## DCSR full source and official filter controls

Source-wide public query HTTP 200, exactly 2197/2197 records validated, 2111 species, 10 forma, 8 nothospecies, 29 subspecies, 39 varietas. Response 3633142 bytes, SHA256 395ab584dcf3ad20a5d3436960f08d6d9f338bfd65f8a782c394010cf874f5bb. Only occurrenceStatusVerbatim (658 records) among candidate scope paths, with generic rather than island-bound occurrence values (478 indigenous exact status to be determined, 126 introduced exact status to be determined, 28 incidental imports, 26 others). No explicit island-level occurrence field across full source. Do not infer island-native records from API taxonomy.

Official extended-search HTML HTTP 200 (58447 bytes, SHA256 6c97559ca2db4001aace0ab0e0ba4fda16cb046295cbc03b728f2f38110c1160), observed select trait-21, 18 explicit indigenous/introduced options (9 geographic units each). Public CSV export control observed. Examples: Aruba indigenous 227/introduced 228; Bonaire 230/231; Curaçao 233/234; Saba 221/222; Sint Eustatius 218/219; Sint Maarten 224/225. Klein Bonaire 243/246, Klein Curaçao 244/247, Saba Bank 245/248. These are provider option IDs, not island join IDs. Saba Bank must not be treated as a terrestrial island. No filtered species CSV yet retrieved; inspect documented request and verify actual filtered outputs before any reconciliation. No protected taxon queries, no native labels promoted, no private data transfer, no email sent.

## Interpretation and decision

Hawaii's demonstrated completeness bottleneck warrants targeted gap acquisition. Caribbean native tree matrix marker-field agreement for Cuba/Jamaica/Aruba supports a botanical-country interpretation; remaining island columns need provider geographic definitions and independent status validation. DCSR full-source API cannot resolve island origin, but explicit per-island public filters justify a separate verified export pilot. Preserve all previous frozen outcomes and original primary test. Article B remains a bounded diagnostic, with source rights and independent validation pending.
