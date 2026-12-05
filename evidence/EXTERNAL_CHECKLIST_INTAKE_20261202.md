# External island checklist intake — 2 December 2026

Protocol frozen before download; all three public provider bulk files successfully downloaded and inspected in corrected [run 46856154846](https://github.com/zuizui0223/island/actions/runs/46856154846), code 937c03bc54fcc2ec0d78a92f7bb34aadb16444a4. Initial [run 46855950504](https://github.com/zuizui0223/island/actions/runs/46855950504) successfully downloaded all three, but Hawaii parser failed because optional XLSX sheet dimensions were absent, and Galapagos failed strict UTF-8 decode. Fixed dimension calculation and explicit CP1252 fallback; three jobs passed. CRC and metadata ZIP SHA256 verified on all three corrected schema artifacts. No protected island/taxon data included in this acquisition job; no raw provider table uploaded. No native labels have been promoted.

| Provider/version | Downloaded bytes / SHA256 | Receipt artifact / result |
|---|---|---|
| [Bedair et al. 2026 Caribbean native trees](https://doi.org/10.5281/zenodo.16414460) | 256535 / d6eb02ef2d2c15ce2208d20c3a3902db291aa3eb11c3843640d345499f08b9e2 | 15590789162; provider MD5 74e6a8b811f4b21a54cd361708a1a467 verified. All trees sheet 3444 rows × 271 columns. Automated header detection not sufficient; location and native-distribution column codebook must be reviewed. Trees only; no absence inference. |
| [Bishop Museum Imada et al. 2025](https://www.plantsofhawaii.org/) | 1282589 / 034f82a0ec1e49a8e96ba78d231b50775836b75b307461c713af755ac11813ea | 15590218509; Checklist wide 3349 rows; Checklist long 9757 including header, 16 columns. Rank, Species, Taxon, Status, Nativity, Island Code, Single-island endemic, Questionable, and island/taxon extirpation flags. 3950 native and 5806 non-native long records according to Nativity field, not yet accepted as literal island-native. |
| [Charles Darwin Foundation historical Magnoliophyta](https://datazone.darwinfoundation.org/en/checklist/checklists-archive) 2018-01-10 | 557070 / 749854b96454f5adfcdbb38c0a47d325e0dc74c80c676ab9f8e956fbcd7a103f | 15591600924; 1547 rows, CP1252, origin/suborigin, taxon status, 13 named island distribution columns plus Darwin and others. Origin codes Na 487, In 918, NG 99, NoData 43. Code definitions, island-presence status and taxonomic rank must be reviewed; historical archive outdated, not a current census. CC BY-NC-SA 4.0 website; archive reuse rights review. |

Schema artifact digests (ZIP SHA256): Caribbean f8e80235b4a6ed7b45b1a155a153680494a9ee82edeaac698c04c873b7f0bc06; Hawaii 6d78885a1c3783e64dea88d6e9c3ffe20ab188a16b1b1316422d871e88981e1f; Galapagos d7276f519e67ec69014da5abd9f354133aaae79420e875a18b7910f3f3e317ee. All are metadata/schema receipts only.

## Outcome-blind geographic opportunity screening

From exact restored parent 928 with 106 tropical eligible islands, broad geographical bounding-box screens (not exact island matching) give:

| Geographic screen | Tropical candidates | Already >=15 literal native genera | Median resolved fraction (all candidates) | Direct island-species rows (all candidates) |
|---|---:|---:|---:|---:|
| Hawai'i (18–23°N, 161–154°W) | 6 | 0 | 0.643 | 549 |
| Galapagos (2°S–2°N, 93–89°W) | 3 | 0 | 0.375 | 162 |
| Caribbean (9–25°N, 90–59°W; includes one non-tropical island) | 33 | 25 | 0.426 | 2174 |

The Caribbean 10–20°N, 80–60°W coarse grid cell alone contains 26 tropical parent candidates, 23 meeting >=15 native genera. The coarse geography is not an exact island identification or source coverage estimate; the native-genus screen is before any new external data match and donor gates. The 6/3 Hawaiian/Galapagos candidates are attractive for broadening geographic representation but cannot alone guarantee the >=30/10/10 well-resolved tropical gate. No status labels have been created.

## Next acquisition gate

1. Review Hawaii Island Names sheet and flag/status code definitions; species-rank accepted exact names, explicit current island presence only; reject questionable/extirpated/hybrid/conflicting/uncertain status. Museum website distinguishes statewide and island status, but confirm the scope of the downloaded long table before assigning literal native. Keep archipelago-native-and-present tier separate when needed.
2. Galapagos codebook: require explicitly accepted taxon, species rank and positive current island record; archipelago origin is not necessarily focal-island origin. Do not equate no mention or doubtful records with absence. Retain date and licensing.
3. Caribbean native tree workbook: resolve actual multi-row location headers and distribution codes from provider; link only explicit named island native records, no country/archipelago-wide propagation or absent-as-nonnative assumption. Review source license and GIFT primary-bibliography overlap. The [Dutch Caribbean Species Register](https://www.dutchcaribbeanspecies.org/content/access-data) documents island-level status, but GBIF DwCA lacks detailed per-island records; customized export needed, not acquired.
4. Match exact public named island units to the reconstructed GSHHG geometry with validated location/shape and one-to-one correspondence; no guessed point-nearest or coarse bounding-box join. Reconcile source statuses only for existing Direct carriers, record conflicts without overwriting originals. Recompute resolved fraction, new supported islands/groups and frozen native-opportunity outcome only after accepted scope. Distinguish independently compiled evidence from re-use of the same GIFT underlying checklist. Rights and final publication review still open.

The first scope-aware exact Hawaii join and all three codebook audits completed. See [join result](EXTERNAL_CHECKLIST_JOIN_RESULT_20261202.md); the native opportunity gate remains unchanged. Galapagos source aggregation and Caribbean botanical-country columns rule out a blanket native promotion.
