# Article B — A-Islands new-source origin corroboration (10 December 2026)

## Purpose and actual source acquisition

A separate published checklist family was selected after the historical island-origin recovery boundary was identified. This is a post-result corroboration and new-source candidate audit, not recovery of the original selected GIFT observation, an independent biological replication, or an attempt to rescue the frozen native support gate. No original status or flora roster is changed.

Source: Schrader et al. (2025), *A-Islands: A vascular plant dataset for biodiversity research and species monitoring on Australian continental islands*, Journal of Vegetation Science 36:e70019, [article DOI](https://doi.org/10.1111/jvs.70019). [Concept DOI](https://doi.org/10.5281/zenodo.10775809) resolved to [version 1.0, DOI 10.5281/zenodo.10775810](https://doi.org/10.5281/zenodo.10775810). The actual downloaded Zenodo record metadata identifies the dataset licence as CC BY 4.0; this licence does not clear the historical B input or certify all underlying observations as independent of GIFT. The published paper describes native and naturalised fields for the respective island where original references indicate them. Do not substitute the national APC status for literal focal-island origin.

The local network could not resolve Zenodo, so the public-only acquisition branch in island [commit f8f8a3c](https://github.com/zuizui0223/island/commit/f8f8a3ce612f0f56af01df13a0da9923d7cef4aa) ran two successful jobs, [run 48493742614](https://github.com/zuizui0223/island/actions/runs/48493742614). It downloaded only the open licensed new dataset and reconstructed the public geography without reading the protected source archive, or sending focal IDs to any provider. The owner-local process independently downloaded both artifacts, verified outer SHA256s and CRC, exact file sizes and all seven Zenodo MD5/SHA256 values and the actual record metadata hash. The reference CSV is CP1252 rather than UTF-8; preserve original bytes and decode explicitly.

- Public dataset artifact 16375299731, SHA256 043edabc43682b5bd149a50b324c634473774dc49a73430ac7cd90f99568907b. Source tables contain 59,773 rows, 1,349 unique lists, 134 references with nonempty citations, and 843 distinct list-associated island IDs. The paper states 844 islands; the downloaded table has 843 distinct list-associated IDs and the shapefile 887 polygons. Report the actual file scope without assuming the reason for the difference.
- Public geography artifact 16375647655, SHA256 b60c9c746f6f0b20758193e0fbe067958ab6309dc6ab1fae56b80c29e2be80b3. Reconstructed GSHHG 2.3.7 high-resolution L1 at the pinned historical code commit 4f298029ce83a1a8c8573f7db48d3a54878aa0d6, all 8,265 public units, extracted all 437 units intersecting the fixed broad Australia bounding box. [Official GSHHG source](https://www.soest.hawaii.edu/wessel/gshhg/), LGPL. All 437 public geometry IDs match frozen geography and maximum relative area difference is 3.30e-16. No historical raw status data was used in hosted CI. The short-lived artifacts contain only independently public licensed input, not the private join.

## Exact local comparison

Owner-local restoration authenticated the original private ZIP and all five frozen input member hashes, including the complete 2,234-species trait reference and 928-island / 81,635-pair focal incidence set. Equal-area polygon intersections use the historical matcher thresholds: both overlaps at least 0.70, IoU at least 0.50, best-vs-second IoU margin at least 0.20 when a second candidate exists. Additional reverse uniqueness rejects multiple provider islands assigned to one GSHHG target. Of 843 list-associated shapes, 77 pass, 36 insufficient overlap and 730 no intersection with the geographically bounded, size-filtered target units. These are not claims that the excluded provider islands lack plants or matching geometry in another universe. Seven accepted matches are in B, comprising 429 focal pairs (87 recorded native, 76 introduced, 266 unresolved). Minimum accepted focal bidirectional overlap 0.936 and IoU 0.925. All 20 focal islands in the coarse Australia screen are in the reconstructed geography; only seven match the source under the stated rules.

Use exact standardized species name as a broad candidate tier. The strict tier additionally requires that the original recorded name itself is the identical unqualified binomial. The source-specific native and naturalized indication flags and positive values are required; a zero, missing flag, invalid code or national APC status alone cannot generate a determination. Opposing explicit states within a row or across rows are held as conflict. Synthetic checks cover zero-only, unindicated, conflicting and unresolved records; no fuzzy synonym or infraspecific collapse. The strict requirement is a deliberately conservative post-result documentary filter, not a measured source-accuracy model.

| Unique focal pairs | Standardized name exact | Original and standardized names exact |
|---|---:|---:|
| Matched any source record | 192 | 69 |
| Explicit nonconflicting native/introduced | 189 | 66 |
| Agreement with recorded original origin | 127 | 57 |
| Disagreement with recorded original origin | 9 | 0 |
| New candidate among original unresolved | 53 | 9 |
| New native candidates | 25 | 4 |
| New introduced candidates | 28 | 5 |
| New candidates with previously matched unresolved GIFT source | 25 | 1 |
| New candidates with no original matched source | 28 | 8 |

The broader 9 disagreements (7 original introduced versus provider native; 2 original native versus provider introduced) occur in the southern extratropical tier and are excluded from the strict tier. That is not proof that taxonomic harmonization caused the disagreements; the stricter tier uses a different subset. No pair with explicit strict evidence has a provider-internal conflict in the expanded tier. New strict candidates occur in three islands: tropical one native candidate on one island, southern extratropical three native and five introduced on two islands. The stricter 9 are **not** the nine external determinations in the earlier conditional tropical quota; no old budget slot, eligibility gate or regional effect has been updated. All 53 broad candidates and 9 strict candidates need original-reference, taxonomic and geographic/time-scope review before adoption.

A separate local descriptive check on the private queue found the nine strict candidates in nine rows, three source lists and three cited works published in 1984, 2012 and 2014 (recorded last survey years 1982, 2014 and 2020). All seven focal A-Islands citation strings and the three strict-candidate citation strings had zero exact normalized text matches in the previously acquired full 951-reference GIFT 3.2 public metadata (NFKD ASCII transliteration, lower case and remove nonalphanumeric characters). Different bibliography formatting or source versions may describe the same work; this is not evidence of independent observations, and old focal GIFT original references remain unknown. The primary cited texts have not been individually adjudicated. Preserve dates and avoid equating archived surveys with the current flora.

## Receipt and disposition

Actual executed [owner-local script](../analysis/source_audit/audit_b_a_islands_20261210.py), SHA256 7fca4eb6d04fcd005a32acde0e3009d361675be3f8426cdd5d176bc2482e03e7, and [anonymous aggregate receipt](../provenance/B_A_ISLANDS_CORROBORATION_20261210.json), SHA256 39abc44f1f24d86bf5c0ebad93d3abaec298598be397336f3cc7364b659119fa, match the executed files exactly. The 212-row private review queue contains source-specific taxon, origin, reference/list, survey-year, spatial-match fields and the frozen origin for inspection; SHA256 41c8ebb831da3a92cc2fb1533e02deff40d2d4730a224cc7f810ff4155089654. No private focal pair, source-list selection or raw queue is committed. All private joined data remain in the authorized local environment.

Local replay requires the exact three ZIPs and the explicitly authorized input option, with output outside Git:

```sh
python analysis/source_audit/audit_b_a_islands_20261210.py \
 --authorized-local-inputs --archive /private/original.zip \
 --public /private/b-a-islands-licensed-public-input-20261210.zip \
 --geometry /private/b-australia-public-historical-geography-20261210.zip \
 --output /private/a-islands-aggregate.json
```

No original selected origin reference was recovered. Zero new labels, new biological fits, native support-gate changes, historical source-rights clearance, reviewer-access approval or submission. A-Islands is a material new source for review, not a replacement of the manuscript's documented-origin frame. Next review the nine strict candidate primary assertions and taxonomic identities underlying the nine broader disagreements, keeping unresolved and adverse evidence separate. Do not repeat the same download or assume the native gate has passed.

## 10 December — bounded A-Islands source-text case review completed

[18-case audit](B_A_ISLANDS_PRIMARY_REVIEW_20261210.md) and [aggregate](../provenance/B_A_ISLANDS_PRIMARY_REVIEW_20261210.json): exact previous 212-row queue reproduced. Four strict new candidates have explicit original island-list introduced codes; one local weed plus regional introduced corroboration; four native candidates have presence/regional-native support only. All nine broader discordances retain the same original binomial plus authorship. Six oppose the official Queensland introduced list (cited Stephens article unavailable); three original census codes indicate mixed or uncertain origin/establishment. No adoption, rights or fit. Source text obtained for 11/18; PDF page-image checks unsuccessful. Close this targeted review; do not claim zero taxonomic error or native gate passage.
