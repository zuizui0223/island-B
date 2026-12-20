# B3 | Ambon and Mindanao voucher review, 20 December 2026

Both candidate native fillers are more distant from each matched mainland comparator than the candidate introductions. The two island pairs were selected after observing that sign. They remain sensitivity cases. A self-replacing introduced population requires evidence of recruitment or persistence independent of repeated planting. Neither herbarium presence nor fruit production establishes this.

## Evidence decisions

- Ambon nutmeg. [NSW501243](https://www.gbif.org/occurrence/2827453083) has native in both submitted establishment fields. The photographed 1913 Robinson 246 label gives Amboina without an explicit wild origin. [L.1782925](https://www.gbif.org/occurrence/2514072549) is another historical sheet, Robinson 245. [De Wilde 1990, p. 244](https://repository.naturalis.nl/pub/525891/BLUM1990035001014.pdf#page=12) explicitly questioned whether Ambon and Banda collections represented wild plants. [Genetic study](https://doi.org/10.1098/rspb.2025.1734) supports southern Moluccan ancestry but pools Ambon and Banda in that geographic inference. Retain Myristica fragrans as a plausible native only.
- Ambon Jatropha curcas. The image of [L.2236303](https://www.gbif.org/occurrence/2516109986) confirms Robinson 333 from Amboina, 1913. A [Waitatiri leaf collection](https://www.elixirpublishers.com/articles/1679650736_201402048.pdf) describes plants in natural conditions. [Waai use survey](https://ojs3.unpatti.ac.id/index.php/rumphius/article/download/2702/2278) does not document seedling recruitment. [Kew](https://powo.science.kew.org/taxon/131462-2) lists introduction to Maluku. Longstanding occurrence is supported, establishment without cultivation remains unresolved.
- Mindanao Calliandra surinamensis. Kew transcriptions record [K000724433](https://www.gbif.org/occurrence/912562004), Bukidnon montane forest, July 1991 with flowers and immature pods, and [K000724434](https://www.gbif.org/occurrence/912561978), Agusan Norte, May 1991, on a road toward mangrove forest. Sheet image requests returned HTTP 403. The two events provide stronger evidence than one occurrence but no direct recruitment evidence. [2022 observation](https://www.gbif.org/occurrence/5897301938) is at a resort, so it cannot validate forest persistence. [K000724435](https://www.gbif.org/occurrence/912561991) from Basey is outside Mindanao. [Co's Digital Flora](https://philippineplants.org/Families/Lauraceae.html) supports native Litsea garciae.
- Search scope included GBIF country specimen queries and approximate island bounding boxes, manually checking locality, date, catalogue, collector and habitat. These queries cannot establish absence of further evidence. Only public voucher metadata and aggregate contrasts are shared.

## Conditional comparison

Sign convention here is native candidate minus introduced candidate, reversed from v20. Within each island the two species match the same rare target and filler profile. Their tree tips are direct. Average path lengths use identical mainland sets. ALLMB and ALLOTB have complete comparator coverage and WP is partial. These trees share inputs. Each island has one matched cell. Mainland species and trees are not independent replicates.

Removing each comparator in turn preserves the sign. In Mindanao the sole mainland legume contributes strongly to the magnitude. Without it the ALLMB difference falls from 89.82 to 24.36. Both candidate natives are magnoliids, so the two contrasts do not separate origin from lineage. No general origin effect can be inferred. The sign-flip calculation is a descriptive calibration of sample size, subject to post-selection.

Actions runs python check.py --live against four GBIF records and summary.json, verifies sensitivities and enumerates both island swaps. To rebuild summary.json privately from the parent, use the v19 directory as PYTHONPATH and run python v21/prepare.py with its original private inputs and tree files. Copy this directory as v21. The check without --live runs offline.
- Verified [NSW501243](https://www.gbif.org/occurrence/2827453083)
- Verified [L.2236303](https://www.gbif.org/occurrence/2516109986)
- Verified [K000724433](https://www.gbif.org/occurrence/912562004)
- Verified [K000724434](https://www.gbif.org/occurrence/912561978)

|Tree|Island|Mainland|Native candidate|Introduced candidate|Difference|LOO range|
|---|---|---|---|---|---|---|
|ALLMB|Ambon|10/10|271.825|247.253|+24.572|22.830 to 27.268|
|ALLMB|Mindanao|3/3|271.825|182.004|+89.821|24.356 to 122.554|
|ALLOTB|Ambon|10/10|271.825|247.253|+24.572|22.830 to 27.268|
|ALLOTB|Mindanao|3/3|271.825|182.004|+89.821|24.356 to 122.554|
|WP|Ambon|6/10|271.824|248.827|+22.998|19.546 to 27.535|
|WP|Mindanao|2/3|271.824|149.271|+122.553|24.356 to 220.751|

Each tree has four paired label configurations. Exploratory upper tail 0.25, absolute tail 0.50.
