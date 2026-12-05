# External checklist reconciliation pilot — 2 December 2026

## Reproducibility

Frozen protocol B 2a2512c9d974e2ad0f28902b2ee49f9d7b7fe622; source implementation a9add9990c6a38d0e3b758c89acdf667272c38ee; [run 46865343413](https://github.com/zuizui0223/island/actions/runs/46865343413) SUCCESS. Both downloads independently checked CRC and metadata ZIP SHA256 in local working environment.

| Receipt | Artifact | ZIP SHA256 | Inner JSON SHA256 |
|---|---|---|---|
| Provider schema/scope | 15594858780 | a4c89b14470edaa2648a3b039cfcb8813462db2233cfba0615c9c7476bc0b14a | 9bfdbfb47233292fa88a35beb43efc0a1fdac3839ba2d090b2689523607af7d2 |
| Anonymous matched candidates | 15595446776 | a8829f9c3f28773a7aff54a72a7db7a7654ef2f66e59fe840faf07504347e6ec | b5fea4104bdefb9ba51be23f13f2853513fa2e2f00283eba0a343f07f8db0522 |

All five protected input member digests, 928 original island IDs, 2,234 Direct complete species, original 81,635 island×species rows (native 7,536; introduced 2,354; unresolved 71,745) checked. Original n10/n15 native-opportunity counts replayed. All three provider files hash-pinned from earlier intake. No original status overwritten, no roster rows added, no candidate promoted to frozen data, no new effect fit, no primary change.

## Hawaii: exact matching succeeded but native opportunity did not increase

Imada et al. 2025 [Technical Report 75](https://hbs.bishopmuseum.org/publications/pdf/tr75.pdf) describes end/ind at the Hawaiian archipelago level, nat as naturalization following human introduction, and island-specific distribution and uncertainty/extirpation flags. Accepted binomials only, rank=species, no lower-rank/mixed statuses. All eight public main-island codes matched workbook Island Names. Flag values confirmed True/False, with 726 single-island-endemic records and 864 island-extirpation flags among the full 9,756 long rows. After filtering, 8,333 exact consistent species-rank long rows remained; 495 native-strict (single-island endemic), 2,008 archipelago-native-present, 4,248 introduced candidates among the eight codes. This is provider-wide coverage, not counts of original species.

Historical 8,265 GSHHG polygons reconstructed and original 928 IDs verified. Six NOAA public label anchors passed unique interior containment and area gate. Niihau and Kahoolawe did not pass point containment; not force-mapped. All six Hawaiian polygons in original 928 parent matched (no need to assign the two nonmatching anchors). The geographic audit is independent of outcomes.

| Candidate scope | Original native | Original introduced | Original unresolved | Matched total |
|---|---:|---:|---:|---:|
| Strict single-island endemic | 2 | 0 | 0 | 2 |
| Archipelago-native + present on island | 26 | 6 | 1 | 33 |
| Introduced (unambiguous naturalized) | 0 | 252 | 33 | 285 |
| Total | 28 | 258 | 34 | 320 |

The six disagreements are archipelago-native-presence versus prior introduced. These may reflect different geographic scope rather than genuine contradictory island-native labels; retain prior introduced and flag. The strict single-island-endemic tier yields no new native. The 33 external naturalization candidates can improve resolution, not native genus richness. One extra archipelago-compatible candidate remains strictly separate from literal native. Of 549 original Direct island-species rows in the six Hawaii geographic-screen islands, original 31 native, 294 introduced, 224 unresolved; 320 exact matched records. No Hawaii island reaches ten or 15 native genera even under the more permissive archipelago-present tier. Global tropical n15 remains 36/14/13, n10 42/17/16. The n15 >=50% resolved tropical support remains 17/8/9 and >=75% remains 1/1/1. No change in primary or prior reported effects. Diagnose missing native trait carriers separately from origin labels, rather than expanding roster silently.

## Galapagos: explicit group geography limitation

The matching [2018 provider report](https://datazone.darwinfoundation.org/media/pdf/checklist/2018Jan10_Jaramillo-Diaz_et_al_Galapagos_Magnoliophyta_Checklist.pdf) Methods explains the island-group aggregation; an island-name column may represent smaller neighboring islands. CSV contains True/blank for island-group presence, 1,133 accepted exact species-rank records, 353 native exact species names under Na and En/Id. Of 162 existing Direct rows in the three candidate island geographic screen, 25 overlap exact archipelago-native names; only one is unresolved. No literal island-native candidate inferred. Source nonmention or blank not taken as absence. Old origin codes and geography are insufficient for independent island-native validation.

## Caribbean native trees: botanical-country rather than physical-island evidence

The two-row workbook header is now resolved: family, scientific_name, lifeForm, introduced_to_botanical_countries, native_to_botanical_countries, followed by geographic columns whose observed marker vocabulary is +/blank. The columns combine island/political units and broad botanical countries across the world, including regional groups and duplicate Martinique.x/y. 3,442 tree taxa. This structure is not an independently verified physical-island origin matrix. Keep the explicit country-distribution evidence separate from literal island-native status and check concordance with the native botanical-country field and source bibliography before any secondary use. No raw source records redistributed. Source [Zenodo 16414460](https://doi.org/10.5281/zenodo.16414460); [USDA/NLM metadata](https://datasetcatalog.nlm.nih.gov/dataset?q=0002361504) reports CC BY 4.0; review source-specific terms prior to final release. Trees only; no absence inference for other growth forms.

## Decision

Original private source readback this turn confirmed exact archive SHA and all 364 member CRCs. Local geographic-screen counts for original Direct records: Hawaii 6 islands / 31 native / 294 introduced / 224 unresolved; Galapagos 3 / 27 / 35 / 100; Caribbean 34 (33 tropical + one other region) / 835 / 5 / 1,334. These screens are not exact named-island matches for Caribbean or Galapagos. The Hawaii pilot did not solve the tropical native-support gate. New priority: test complete independent Hawaiian checklist against the 2,234 frozen global trait carriers (no original roster alteration), and retrieve island-specific native/introduced classifications from the official Dutch Caribbean Species Register (DCSR). Its provider explicitly distinguishes per-island indigenous code 1, established introduced code 2, absent/extirpated 0 and uncertain statuses; [official access](https://www.dutchcaribbeanspecies.org/content/access-data) documents taxon API and limited CSV export. Test whether the documented API exposes these island-level attributes. Do not infer them from DwCA or from archipelago presence; no provider email sent. No private source release, data-rights clearance or biological replication asserted.
