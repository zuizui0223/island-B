# B3 | Island origin audit, 20 December 2026

The introduced-minus-native contrast is positive in all six screened blocks. The linked absolute-score probabilities are 0.094 (ALLMB) and 0.172 (ALLOTB). The two extra candidate islands both have negative contrasts. Their inclusion is conditional and cannot establish a general reversal. No robust two-sided confirmation.

## Origin decisions

Targeted audit of comparisons driving inclusion or adding blocks, using v19 local rules elsewhere. This does not certify every historical status or wild establishment. No absence of a checklist record was coded as native. An island occurrence, a planted population and naturalization are different evidence.

- Java. [ICRAF](https://db.agroforestri.id/species/properties/Acacia_mearnsii) reports commercial planting of A. mearnsii on Java. [Kew](https://powo.science.kew.org/taxon/470873-1) restricts native A. melanoxylon to Australia. [PROSEA](https://plantuse.plantnet.org/en/Litsea_garciae_%28PROSEA%29) describes Litsea garciae cultivated in Java. [Co's Digital Flora](https://philippineplants.org/Families/Lauraceae.html) also lists Java in distribution, without resolving native status there. Exclude all three from native controls. GloNAF region 1874, SEAMEO BIOTROP, lists Sagittaria platyphylla and Alternanthera philoxeroides as naturalized. The latter conflicts with the legacy native code. No eligible matched comparison remains.
- Ambon, Maluku. The [Waai inventory](https://ojs3.unpatti.ac.id/index.php/rumphius/article/download/2702/2278) reports medicinal use of Jatropha curcas. [Kew](https://powo.science.kew.org/taxon/131462-2) records introduction in Maluku. [Nutmeg genetics](https://pubmed.ncbi.nlm.nih.gov/41983383/) groups Ambon and Banda and supports a southern Moluccan origin. Neither wild local establishment of Jatropha nor the native status of individual Ambon nutmeg records is secured. A assumes introduced Jatropha and native Myristica fragrans.
- Mindanao. [Co's Digital Flora](https://philippineplants.org/Families/Lauraceae.html) lists native Litsea garciae including Mindanao. [Kew voucher K000724433](https://records.data.kew.org/occurrences/36b93453-0c69-4dd1-9a28-e1248bc68cf7) locates Calliandra surinamensis in Bukidnon outside its [South American native range](https://powo.science.kew.org/taxon/urn:lsid:ipni.org:names:316281-2). Naturalization remains unclear. M treats this occurrence as introduced.
- Santo Antão. [Local inventory](https://api.eciencia.cv/server/api/core/bitstreams/083bb4c4-8901-4948-814d-54103353076c/content) confirms Parietaria judaica. GIFT ref 73 list 469 calls both it and Dysphania ambrosioides introduced. C permits regional WCVP native status for Parietaria only as a stress test.
- Efate. The [Vanuatu checklist](https://pvnh.net/wp-content/uploads/2023/12/checklist_original_pub.pdf) lists both Macroptilium atropurpureum and Vitex negundo as introduced and flags identification uncertainty for Vitex. No new pair.
- Jamaica. [Ipomoea jamaicensis](https://powo.science.kew.org/taxon/269112-1) native and [Fuchsia magellanica](https://powo.science.kew.org/taxon/urn:lsid:ipni.org:names:612572-1) introduced per Kew. The latter is a v19 addition with unresolved GIFT status. Also omit Jamaica as sensitivity.
- Hawaii. [Bishop Museum checklist](https://hbs.bishopmuseum.org/publications/pdf/tr69.pdf) and Plants of Hawaii support the relevant naturalized labels including [Fuchsia](https://plantsofhawaii.org/detail/%7BE889C532-E06A-4DF5-A0A2-2AA5AFA9CFC3%7D) on Kauai, Maui and Hawaii. Native checks include [Bonamia](https://nativeplants.hawaii.edu/plants/bonamia-menziesii/), [Vitex](https://nativeplants.hawaii.edu/plants/vitex-rotundifolia/), [Tetramolopium](https://naturalhistory2.si.edu/botany/hawaiianflora/speciesdescr.cfm?genus=Tetramolopium&species=remyi) and [Ipomoea](https://plantsofhawaii.org/detail/%7B81D6C80D-B9E1-48BF-9A0E-461A4739AED8%7D).

## Analysis

The screened panel reproduces v19 native. No newly verified island passes the full matching screen. Suffix 0 uses all eligible blocks, positive suffixes on screened, M, A, MA and MAC give every maximum subset of whole blocks without shared fillers. MA and MAC combine the indicated assumptions. Dual requires WCVP agreement on both sides.

For fill and both, enumerate maximal compatible sets of intact island × rare target × filler profile cells. No filler can occur across blocks. Both also prohibits overlap involving any original mainland comparison species including unmatched names. Maximize number of blocks, then islands, then cells, without distances. Both tied solutions retain 23 of 48 cells, nine islands and five blocks. Four blocks are positive. Scaled absolute p ranges from 0.023 to 0.063 for ALLMB and 0.172 to 0.203 for ALLOTB. Unscaled absolute p exceeds 0.14 throughout. Changing retained cells changes the estimand. No independence from related lineages, shared environments or nearby block boundaries is guaranteed.

Use the v18 linked conditional randomization. Average species within origin, compare within cells, then average within islands and blocks with equal block weights. Assign each filler one label across islands, fixing mixed statuses, maintaining counts by cell. The statistic sums null-centred block contrasts and divides by their Euclidean norm. Exact inclusive tails use the whole feasible distribution. Multiple exploratory checks are unadjusted and not independent replications.

GitHub runs check.py on aggregated frequencies. To regenerate privately, copy this folder as v20 beside v19 with the same red_private.pkl and tree-specific private inputs, then run python v20/audit.py, python v20/independent.py and python v20/check.py from the parent. Python 3.12, NumPy and pandas. No original occurrence table distributed.

|panel|islands|blocks|components|observed|expected|N|P upper scaled|P abs scaled|P upper mean|P abs mean|P signs ≥ observed|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|ALLMB/screened/0|11|6|2|50.841|2.0433|64|0.046875|0.093750|0.046875|0.109375|0.093750|
|ALLMB/screened/1|4|3|3|77.6462|0.0|128|0.046875|0.109375|0.046875|0.132812|0.187500|
|ALLMB/screened/2|4|3|3|78.8054|-0.0|64|0.093750|0.156250|0.093750|0.156250|0.187500|
|ALLMB/noJAM/0|10|5|2|30.55|2.4519|64|0.046875|0.046875|0.046875|0.156250|0.093750|
|ALLMB/noHAW/0|5|4|3|69.1577|2.7716|64|0.093750|0.156250|0.093750|0.156250|0.187500|
|ALLMB/dual/0|10|5|2|46.7143|-0.4203|192|0.031250|0.057292|0.036458|0.062500|0.052083|
|ALLMB/M/0|12|7|3|30.7464|1.7514|128|0.242188|0.429688|0.242188|0.429688|0.156250|
|ALLMB/M/1|5|4|4|35.7793|0.0|256|0.234375|0.523438|0.234375|0.527344|0.406250|
|ALLMB/M/2|5|4|4|36.6488|0.0|128|0.265625|0.546875|0.265625|0.546875|0.406250|
|ALLMB/A/0|12|7|3|40.0677|1.7514|128|0.117188|0.171875|0.117188|0.179688|0.156250|
|ALLMB/A/1|5|4|4|52.0916|0.0|256|0.117188|0.203125|0.093750|0.199219|0.406250|
|ALLMB/A/2|5|4|4|52.9611|0.0|128|0.140625|0.203125|0.140625|0.234375|0.406250|
|ALLMB/MA/0|13|8|4|23.8316|1.5325|256|0.277344|0.492188|0.277344|0.492188|0.230469|
|ALLMB/MA/1|6|5|5|23.7091|0.0|512|0.275391|0.576172|0.277344|0.580078|0.593750|
|ALLMB/MA/2|6|5|5|24.4046|0.0|256|0.296875|0.585938|0.296875|0.593750|0.593750|
|ALLMB/MAC/0|14|9|5|21.5821|1.3622|512|0.263672|0.476562|0.265625|0.478516|0.166016|
|ALLMB/MAC/1|7|6|6|20.3552|0.0|1024|0.266602|0.565430|0.271484|0.573242|0.421875|
|ALLMB/MAC/2|7|6|6|20.9349|-0.0|512|0.283203|0.568359|0.285156|0.576172|0.421875|
|ALLOTB/screened/0|11|6|2|46.5063|2.0384|64|0.109375|0.171875|0.140625|0.203125|0.093750|
|ALLOTB/screened/1|4|3|3|68.9475|0.0|128|0.078125|0.164062|0.093750|0.195312|0.156250|
|ALLOTB/screened/2|4|3|3|70.1263|0.0|64|0.156250|0.218750|0.156250|0.218750|0.156250|
|ALLOTB/noJAM/0|10|5|2|25.3483|2.4461|64|0.078125|0.078125|0.140625|0.265625|0.093750|
|ALLOTB/noHAW/0|5|4|3|62.6557|2.7643|64|0.156250|0.218750|0.156250|0.218750|0.156250|
|ALLOTB/dual/0|10|5|2|41.8052|-0.4203|192|0.125000|0.255208|0.119792|0.239583|0.239583|
|ALLOTB/M/0|12|7|3|27.0309|1.7472|128|0.289062|0.500000|0.289062|0.500000|0.156250|
|ALLOTB/M/1|5|4|4|29.2553|0.0|256|0.281250|0.578125|0.296875|0.597656|0.359375|
|ALLOTB/M/2|5|4|4|30.1394|0.0|128|0.296875|0.578125|0.312500|0.593750|0.359375|
|ALLOTB/A/0|12|7|3|36.3522|1.7472|128|0.148438|0.242188|0.164062|0.273438|0.156250|
|ALLOTB/A/1|5|4|4|45.5676|0.0|256|0.171875|0.316406|0.179688|0.316406|0.359375|
|ALLOTB/A/2|5|4|4|46.4517|0.0|128|0.171875|0.328125|0.187500|0.343750|0.359375|
|ALLOTB/MA/0|13|8|4|20.5805|1.5288|256|0.300781|0.570312|0.300781|0.570312|0.230469|
|ALLOTB/MA/1|6|5|5|18.4899|0.0|512|0.335938|0.658203|0.339844|0.658203|0.546875|
|ALLOTB/MA/2|6|5|5|19.1971|-0.0|256|0.324219|0.652344|0.335938|0.671875|0.546875|
|ALLOTB/MAC/0|14|9|5|18.6923|1.3589|512|0.292969|0.552734|0.292969|0.556641|0.166016|
|ALLOTB/MAC/1|7|6|6|16.0059|0.0|1024|0.326172|0.644531|0.330078|0.645508|0.382812|
|ALLOTB/MAC/2|7|6|6|16.5953|0.0|512|0.318359|0.638672|0.326172|0.654297|0.382812|
|ALLMB/fill/1|9|5|5|55.8055|0.2347|128|0.046875|0.062500|0.046875|0.171875|0.250000|
|ALLMB/fill/2|9|5|5|55.11|0.2347|256|0.023438|0.023438|0.023438|0.148438|0.250000|
|ALLMB/both/1|9|5|5|55.8055|0.2347|128|0.046875|0.062500|0.046875|0.171875|0.250000|
|ALLMB/both/2|9|5|5|55.11|0.2347|256|0.023438|0.023438|0.023438|0.148438|0.250000|
|ALLOTB/fill/1|9|5|5|45.373|0.2347|128|0.140625|0.203125|0.140625|0.265625|0.250000|
|ALLOTB/fill/2|9|5|5|44.6657|0.2347|256|0.101562|0.171875|0.164062|0.289062|0.250000|
|ALLOTB/both/1|9|5|5|45.373|0.2347|128|0.140625|0.203125|0.140625|0.265625|0.250000|
|ALLOTB/both/2|9|5|5|44.6657|0.2347|256|0.101562|0.171875|0.164062|0.289062|0.250000|
