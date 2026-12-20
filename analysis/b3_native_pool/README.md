# B3 | Native candidates around rare floral profiles

20 December 2026. Exploratory follow-up. Within-island origin contrasts are available for 11 screened islands and two provisional pairs. The eastern comparison represents only Ambon and Mindanao. Their origin and establishment uncertainties remain as in v21.

## Candidate pool

Use the v19 tropical island lists, floral classes and mainland donors. A gap is a rare target with a one-trait mismatch neighbour in the missing donor set and no such neighbour among shared species. An island species outside that source set can fill a gap if it differs from its target in exactly one of colour, form or symmetry. Count each accepted species once over the union of gaps on that island. This is measured capacity within the available trait data. Species absent from the island records are not inferred available.

Tag uses native island records. Range uses island occurrences inside the WCVP regional native distribution, with local introduced, conflict, strict GloNAF and WCVP alien records excluded. It includes unresolved island origins. Missing status coverage is blank. Zero means no eligible records after screening. Of 106 tropical islands, 62 have a native label in the canonical inventory and 101 have a mapped region. Native inventories can still be incomplete. Names unresolved in WCVP retain their original binomial for counting.

All includes focal fillers. Exclude removes the union of all matched species across both trees and both panels from every island. Target additionally limits the remaining candidates to rare targets used in the origin contrasts. All 11 screened islands have zero tagged alternatives for those exact targets. Under regional assignments just one of 13 has an alternative. The target-specific interaction is unidentifiable after one-block deletion. Broad allows any of the 37 rare targets and shared flora, excluding focal taxa.

Rooted PD sums the unique branches linking mapped tips to the tree root. A singleton therefore has positive PD. MPD averages pairwise paths when two or more tips are mapped. Direct mapping uses v19 binomials and unique synonyms. Expected PD averages over uniform independent congeneric placements for missing tips by calculating each branch's inclusion probability. Undefined when no congener is available. The complete check drops islands requiring imputation. Five Hawaiian islands have the same unmapped singleton in the expanded exclusion pool.

## Models and validation

D is introduced minus native mean phylogenetic distance to the same missing mainland neighbours. Compare within island, target and filler profile. Average cells equally within island and weight islands inversely by block size. Regressing D on log2(1 + richness) or expected PD per 100 branch units estimates the matched origin interaction. Negative slopes favour the hypothesis. Joint adds PD to richness. Gap adjustment adds richness to the number of gaps on the log2(1 + count) scale. Models with singular or poorly conditioned training folds are skipped. In the screened tag panel the two predictors cannot be stably separated. Linked labels, offset sensitivity and disjoint cell selection follow v22. Linked is a joint exchangeability test. Offset subtracts the estimated overall contrast first. Disjoint tests permute block responses. All remain exploratory without multiplicity corrections. Disjointness applies to outcome taxa and cannot guarantee independence of candidate pools.

Hold out Jamaica, Ambon and Mindanao together. Train on the other 10 islands. The observed difference between Jamaica and the average of the other two islands is +209.49. After removing focal species, predicted differences are -6.49 for richness and -3.31 for expected PD on ALLMB. ALLOTB also predicts the wrong direction. Joint predictions are +3.17 and -23.81. Neither model reliably predicts the geographic contrast. Leave-one-block-out RMSE weights held-out blocks equally. A disjoint subset retaining all three cases gives PD block permutation p = 0.0028 and 0.0278, but other tied subsets omit Ambon and fail to replicate this evidence. These subsets overlap and do not validate the three-island contrast out of sample.

## Replay

Actions runs check.py to recompute weighted slopes, held-out differences and tail fractions from aggregate inputs. Private preparation uses the v19 files including red_private.pkl, matches_private.csv, orig.zip, p3, trees and WCVP crosswalk. Copy this folder as v23 and run python v23/pool.py followed by python v23/model.py from the parent with Python 3.12, pandas and NumPy. Per-island outputs are excluded from GitHub.
|Panel|Islands|Blocks|Slope|Linked p|Offset p|Block RMSE base / fitted|Held-out predicted gap|Disjoint p|
|---|---|---|---|---|---|---|---|---|
|ALLMB/base/tag/all/S|11|6|-52.711|0.5000|0.4531|57.67 / 60.99|||
|ALLMB/base/tag/all/PD|11|6|-29.781|0.5000|0.4688|57.67 / 61.77|||
|ALLMB/base/tag/all/direct|11|6|-29.264|0.5469|0.4844|57.67 / 62.86|||
|ALLMB/base/tag/exclude/S|11|6|-13.383|0.6406|0.5938|57.67 / 63.94|||
|ALLMB/base/tag/exclude/PD|11|6|-6.556|0.6562|0.5625|57.67 / 63.38|||
|ALLMB/base/tag/exclude/gap_adj|11|6|20.907|0.2969|0.2188|51.10 / 46.30|||
|ALLMB/base/tag/broad/S|11|6|24.984|0.5781|0.1875|57.67 / 40.28|||
|ALLMB/base/range/all/S|11|6|-45.915|0.5000|0.4531|57.67 / 61.45|||
|ALLMB/base/range/all/PD|11|6|-18.126|0.5000|0.4688|57.67 / 61.81|||
|ALLMB/base/range/all/direct|11|6|-19.245|0.6875|0.4688|57.67 / 64.80|||
|ALLMB/base/range/exclude/S|11|6|-28.450|0.7500|0.5000|57.67 / 66.52|||
|ALLMB/base/range/exclude/PD|11|6|-11.603|0.7344|0.4688|57.67 / 66.18|||
|ALLMB/base/range/exclude/joint|11|6|-66.063|0.2344|0.2812|66.52 / 72.58|||
|ALLMB/base/range/exclude/gap_adj|11|6|37.492|0.4062|0.3125|51.10 / 44.38|||
|ALLMB/base/range/broad/S|11|6|31.883|0.8906|0.1719|57.67 / 28.19|||
|ALLMB/base/tag/exclude/S_complete|9|6|-8.989|0.7031|0.7188|57.02 / 61.56|||
|ALLMB/base/tag/exclude/PD_complete|9|6|-4.040|0.6719|0.7031|57.02 / 62.20|||
|ALLMB/base/tag/exclude/S_sep1|9|5|-28.115|0.6562|0.5234|66.85 / 72.15||0.7000|
|ALLMB/base/tag/exclude/PD_sep1|9|5|-8.649|0.6562|0.5234|66.85 / 72.15||0.7000|
|ALLMB/base/tag/exclude/S_sep2|9|5|-14.082|0.6250|0.5703|67.07 / 78.32||0.7000|
|ALLMB/base/tag/exclude/PD_sep2|9|5|-7.413|0.6250|0.5312|67.07 / 73.06||0.6500|
|ALLMB/MA/range/all/S|13|8|-54.426|0.4102|0.3320|74.02 / 76.26|13.62||
|ALLMB/MA/range/all/PD|13|8|-23.797|0.2969|0.2188|74.02 / 73.51|11.82||
|ALLMB/MA/range/all/direct|13|8|-27.880|0.2852|0.1719|74.02 / 71.15|2.71||
|ALLMB/MA/range/exclude/S|13|8|-50.236|0.3711|0.2266|74.02 / 75.88|-6.49||
|ALLMB/MA/range/exclude/PD|13|8|-19.568|0.2891|0.2109|74.02 / 73.56|-3.31||
|ALLMB/MA/range/exclude/joint|13|8|-85.274|0.1016|0.1367|75.88 / 77.26|3.17||
|ALLMB/MA/range/exclude/gap_adj|13|8|-52.895|0.1797|0.2070|100.22 / 100.74|1.34||
|ALLMB/MA/range/broad/S|13|8|-0.998|0.9766|0.9141|74.02 / 103.30|12.30||
|ALLMB/MA/range/exclude/S_complete|8|7|-40.675|0.3281|0.2344|80.13 / 83.74|||
|ALLMB/MA/range/exclude/PD_complete|8|7|-15.585|0.3047|0.2109|80.13 / 82.14|||
|ALLMB/MA/range/exclude/S_sep1|10|6|-76.477|0.2773|0.2344|87.67 / 81.63||0.0944|
|ALLMB/MA/range/exclude/PD_sep1|10|6|-25.947|0.2773|0.2344|87.67 / 80.11||0.0778|
|ALLMB/MA/range/exclude/S_sep2|10|6|-59.168|0.3105|0.2441|87.57 / 95.48||0.1694|
|ALLMB/MA/range/exclude/PD_sep2|10|6|-23.552|0.3105|0.2344|87.57 / 84.68||0.1056|
|ALLMB/MA/range/exclude/S_sep3|10|6|-95.554|0.1523|0.1445|90.66 / 60.76||0.0056|
|ALLMB/MA/range/exclude/PD_sep3|10|6|-32.635|0.1523|0.1406|90.66 / 61.43||0.0028|
|ALLOTB/base/tag/all/S|11|6|-43.339|0.5781|0.4844|59.45 / 72.25|||
|ALLOTB/base/tag/all/PD|11|6|-20.867|0.6719|0.4844|59.45 / 73.97|||
|ALLOTB/base/tag/all/direct|11|6|-19.749|0.7188|0.5312|59.45 / 74.11|||
|ALLOTB/base/tag/exclude/S|11|6|-9.098|0.7969|0.7188|59.45 / 66.46|||
|ALLOTB/base/tag/exclude/PD|11|6|-4.079|0.7812|0.7188|59.45 / 66.70|||
|ALLOTB/base/tag/exclude/gap_adj|11|6|22.047|0.2812|0.1875|74.25 / 70.51|||
|ALLOTB/base/tag/broad/S|11|6|25.251|0.5469|0.1875|59.45 / 47.08|||
|ALLOTB/base/range/all/S|11|6|-37.728|0.5625|0.4844|59.45 / 73.74|||
|ALLOTB/base/range/all/PD|11|6|-13.779|0.6562|0.5000|59.45 / 73.85|||
|ALLOTB/base/range/all/direct|11|6|-13.434|0.7500|0.5312|59.45 / 75.17|||
|ALLOTB/base/range/exclude/S|11|6|-21.684|0.7656|0.5938|59.45 / 74.40|||
|ALLOTB/base/range/exclude/PD|11|6|-8.172|0.7500|0.5625|59.45 / 75.26|||
|ALLOTB/base/range/exclude/joint|11|6|-113.883|0.2344|0.3125|74.40 / 74.88|||
|ALLOTB/base/range/exclude/gap_adj|11|6|41.755|0.3438|0.1875|74.25 / 69.23|||
|ALLOTB/base/range/broad/S|11|6|32.415|0.8438|0.1719|59.45 / 38.64|||
|ALLOTB/base/tag/exclude/S_complete|9|6|-5.232|0.8203|0.8281|58.92 / 64.08|||
|ALLOTB/base/tag/exclude/PD_complete|9|6|-2.111|0.8203|0.8438|58.92 / 64.73|||
|ALLOTB/base/tag/exclude/S_sep1|9|5|-13.538|0.8281|0.7422|70.75 / 78.40||0.9000|
|ALLOTB/base/tag/exclude/PD_sep1|9|5|-4.165|0.8281|0.7422|70.75 / 78.40||0.9000|
|ALLOTB/base/tag/exclude/S_sep2|9|5|-6.347|0.8203|0.8047|70.80 / 81.26||0.9500|
|ALLOTB/base/tag/exclude/PD_sep2|9|5|-3.127|0.7969|0.7695|70.80 / 79.20||0.9000|
|ALLOTB/MA/range/all/S|13|8|-46.094|0.4766|0.4375|73.42 / 82.47|-3.52||
|ALLOTB/MA/range/all/PD|13|8|-18.820|0.4375|0.3906|73.42 / 81.11|-9.15||
|ALLOTB/MA/range/all/direct|13|8|-21.613|0.4258|0.3125|73.42 / 79.73|-20.20||
|ALLOTB/MA/range/exclude/S|13|8|-43.548|0.4492|0.3438|73.42 / 81.34|-24.28||
|ALLOTB/MA/range/exclude/PD|13|8|-15.444|0.4531|0.3359|73.42 / 81.72|-22.74||
|ALLOTB/MA/range/exclude/joint|13|8|-39.969|0.5742|0.6602|81.34 / 85.31|-23.81||
|ALLOTB/MA/range/exclude/gap_adj|13|8|-47.163|0.2422|0.2695|105.16 / 108.48|-22.99||
|ALLOTB/MA/range/broad/S|13|8|0.033|0.9961|0.9961|73.42 / 102.85|8.34||
|ALLOTB/MA/range/exclude/S_complete|8|7|-35.634|0.4258|0.2969|79.59 / 86.69|||
|ALLOTB/MA/range/exclude/PD_complete|8|7|-12.500|0.4297|0.3047|79.59 / 86.72|||
|ALLOTB/MA/range/exclude/S_sep1|10|6|-60.467|0.3398|0.3281|86.67 / 97.33||0.2333|
|ALLOTB/MA/range/exclude/PD_sep1|10|6|-20.391|0.3711|0.3281|86.67 / 97.11||0.2222|
|ALLOTB/MA/range/exclude/S_sep2|10|6|-45.679|0.4668|0.3672|86.48 / 104.82||0.2806|
|ALLOTB/MA/range/exclude/PD_sep2|10|6|-16.093|0.4668|0.3672|86.48 / 102.57||0.2750|
|ALLOTB/MA/range/exclude/S_sep3|10|6|-79.569|0.2305|0.2422|88.09 / 81.58||0.0278|
|ALLOTB/MA/range/exclude/PD_sep3|10|6|-26.984|0.2461|0.2500|88.09 / 83.51||0.0278|
