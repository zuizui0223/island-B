# Exact Article B input metadata availability — 5 December 2026

[Source run 47477665252](https://github.com/zuizui0223/island/actions/runs/47477665252), source commit a34eb44641ab8a7e5de5a20026d2fd3b30b0f016, SUCCESS. Artifact 15914696683 ZIP SHA256 5d5ea9695b9301cce48f48228d0922986e0215a41eb9c7032d024a56c6515102 (matches GitHub metadata), CRC verified locally. Sole member anonymous_input_provenance.json SHA256 49b0dfa44f36ae8fd1374f508fe0d711f033e68307bc32d4ba34ac2e8763e8cb. All five frozen member digests and the historical 928-island, 2,234-species cohort replayed.

| Component | Exact scope | Metadata retained under the fixed field allowlist |
|---|---|---|
| Three-axis Direct trait reference | 6,702 values: 3,583 high, 3,119 medium | No nonempty source locator field detected by the allowlist; 0/6,702, all three axes. This is a finding about the compact historical input, not proof that no upstream provenance survives. |
| Frozen island status | 81,635 island-species records | No tested GBIF download/citation/lineage/license field present. |
| Five-donor assignments | 4,640 rows, 300 distinct donor regions | No tested reference/version field present. |
| Frozen donor carrier records | 36,689 rows, 1,801 species, 298 regions before focal-name exclusion | All 36,689 rows retain list_ID; 321 distinct lists. No tested ref_ID, citation, licence or GIFT version field present. |

Actual redistribution permission remains uncertified. The donor list IDs provide a concrete historical metadata recovery key, but fresh GIFT records cannot silently be substituted for the historical lists or inferred to carry the same primary references. Two of 300 selected donor regions lack complete-reference carriers; do not count donor-region assignment as trait coverage. Trait source attribution requires upstream evidence lineage/record recovery, not extrapolation from Chapter 1's rights-filtered database. No identifiers or source-linked rows exported. No scientific or status changes.

The immediate new biological task is separate: test the Article A–B same-carrier association using corrected isolation and measured SC/SI with B's fixed morphology reference. See [bridge protocol](ARTICLE_A_B_SAME_CARRIER_BRIDGE_PROTOCOL_20261205.md).
