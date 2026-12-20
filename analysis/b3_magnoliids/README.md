# B3 | Does native magnoliid richness modify the origin contrast?

20 December 2026. Exploratory follow-up motivated by Ambon and Mindanao. Neither island provides an independent confirmation.

## Interpretation

Define D as phylogenetic distance for introductions minus distance for natives to the same missing mainland neighbours. A negative slope is predicted, together with D positive at low richness and negative at high richness. In 11 screened islands the slopes are +26.70 and +25.40 under ALLMB and ALLOTB. The observed sign is opposite the prediction. When adding both uncertain pairs and using regional ranges for all 13 islands, slopes are -12.63 and -11.92. Linked absolute tail proportions are 0.512 and 0.520. Estimates cross zero under single block deletion. With range counts in the same 11 islands, slopes are +30.40 and +30.02. Adding Mindanao alone reverses the sign, adding Ambon alone does not.

Across disjoint block subsets, tests allowing an overall origin difference give two-sided p from 0.547 to 0.758 for the expanded sample. One screened subset gives p = 0.042 on ALLMB in the opposite direction. Removing Jamaica from the 13-island analysis gives linked absolute probabilities 0.012 and 0.020. This exclusion is post hoc, depends on both uncertain cases, and does not support a general rule. Magnoliid and other native richness are highly correlated (weighted log correlations 0.98 and 0.96). Adjusted slopes are unstable. No multiplicity correction.

## Data

Use the v20 matched sample with Java excluded. M adds Mindanao, A adds Ambon and MA adds both under the provisional assumptions in v21. Count unique accepted species using the entire available canonical island record set, outside the focal trait filter. Remove all matched filler IDs across the union of both trees and samples before counting on any island. Resolve species names to a single accepted WCVP ID using the v19 release. Exclude conflicted and introduced records and WCVP alien flags. Exclude unmatched names. Counts measure documented richness within the data, with uneven inventory effort.

Magnoliids cover Canellales, Magnoliales, Laurales and Piperales following [APG IV](https://www.bfa.fcnym.unlp.edu.ar/catalogo/doc_num.php?explnum_id=1843). The family list allows segregate names within Aristolochiaceae. Tag requires a native island record, dual also requires WCVP native range agreement. Range uses island occurrences consistent with the regional native range, including taxa of unresolved local origin. Ambon and Mindanao lack origin assignments throughout the canonical inventory. Their tagged counts are missing, not zero. No regional inference qualifies either disputed pair for the screened sample. Trim excludes Lauraceae and Myristicaceae from the predictor.

## Estimation and replay

Fit D = intercept + beta log2(1 + magnoliid richness) to island contrasts with each spatial block receiving equal total weight. This is the origin by richness term of a matched fixed-effect model with equal weight to each origin in each island × rare target × filler profile cell and equal cell weights per island. The main effect of island richness is absorbed by the matching. Adjust adds log2(1 + other native richness) to the contrast regression. Endpoint fitted gaps are diagnostic only.

Linked p compares absolute slopes across all admissible label assignments, keeping origins linked across islands and preserving cell counts as in v18. This tests a joint null of exchangeable origin labels and can respond to an overall origin effect. Offset p repeats after removing the observed weighted mean difference from introduced responses as a plug-in sensitivity. Neither is an exact test for an arbitrary nuisance origin effect. For the separate rows, maximize the number of blocks, islands and cells in that order while disallowing any overlap of filler or missing mainland species across blocks. Report every tied optimum. Regress block means of D on block means of log richness and permute block responses with the intercept retained. This targets a slope under exchangeable blocks. Shared evolutionary history and regional inventory differences can still matter.

From the parent directory, supply v19 private inputs, orig.zip and the WCVP release, then run python v22/rich.py and python v22/model.py. Use Python 3.12 with pandas and NumPy. GitHub Actions runs check.py to solve the regression normal equations from aggregates, verify earlier contrasts, and calculate inclusive probabilities from enumeration counts. Individual records are excluded.
|Panel|Islands|Blocks|Cells|Slope|Linked p|Offset p|Slope omitting one block|Predicted gap at min / max|Separate block slope and p|
|---|---|---|---|---|---|---|---|---|---|
|ALLMB/base/tag|11|6|48|26.702|0.9375|0.3125|-5.06 to 45.91|-2.58 / 114.09||
|ALLMB/base/tag_adjust|11|6|48|-32.418|0.5781|0.4844|-53.29 to 41.90|||
|ALLMB/base/tag_trim|11|6|48|22.673|0.8438|0.3750|-4.03 to 47.18|-2.26 / 103.03||
|ALLMB/base/dual|11|6|48|26.870|0.9375|0.2500|-5.56 to 46.04|-2.64 / 114.76||
|ALLMB/base/dual_adjust|11|6|48|-25.072|0.6094|0.6250|-49.10 to 46.38|||
|ALLMB/base/dual_trim|11|6|48|22.850|0.9375|0.3594|-4.37 to 47.44|-2.43 / 103.68||
|ALLMB/base/range|11|6|48|30.403|0.9688|0.2344|-11.69 to 51.05|0.28 / 112.10||
|ALLMB/base/range_adjust|11|6|48|-12.053|0.9844|0.9531|-53.95 to 10.52|||
|ALLMB/base/range_trim|11|6|48|28.110|0.9531|0.2969|-10.56 to 53.92|0.66 / 103.89||
|ALLMB/base/separate1|9|5|23|46.086|0.8672|0.1172|18.77 to 52.44|9.09 / 145.23|48.59, 0.0417|
|ALLMB/base/separate2|9|5|23|27.186|0.8320|0.1836|-0.52 to 52.44|-2.30 / 116.48|28.23, 0.1583|
|ALLMB/base/noHAW|5|4|5|26.010|0.8438|0.1875|1.35 to 42.81|15.08 / 128.72||
|ALLMB/base/noJAM|10|5|47|-5.060|0.8438|0.7188|-12.03 to 2.27|38.28 / 25.61||
|ALLMB/M/range|12|7|49|-10.592|0.5234|0.6484|-29.45 to 30.40|53.24 / 1.47||
|ALLMB/A/range|12|7|49|15.558|0.9844|0.7422|-22.27 to 30.40|11.30 / 68.52||
|ALLMB/MA/range|13|8|50|-12.633|0.5117|0.5586|-29.62 to 15.56|51.99 / -9.76||
|ALLMB/MA/range_adjust|13|8|50|-122.670|0.1445|0.1523|-154.38 to -60.91|||
|ALLMB/MA/range_trim|13|8|50|-10.034|0.5586|0.5625|-31.78 to 23.30|45.80 / 0.10||
|ALLMB/MA/separate1|10|6|24|-15.057|0.5703|0.7344|-36.99 to 48.95|56.18 / -4.64|-14.36, 0.5472|
|ALLMB/MA/separate2|10|6|24|-11.167|0.5273|0.6836|-29.17 to 29.94|56.35 / 1.78|-10.63, 0.6639|
|ALLMB/MA/separate3|10|6|24|-17.157|0.5781|0.6719|-37.26 to 34.44|53.11 / -16.20|-16.36, 0.5917|
|ALLMB/MA/noHAW|7|6|7|-13.958|0.5234|0.5547|-29.65 to 15.32|60.80 / -7.42||
|ALLMB/MA/noJAM|12|7|49|-29.624|0.0117|0.0195|-35.84 to -22.27|65.37 / -79.42||
|ALLOTB/base/tag|11|6|48|25.401|0.9375|0.4531|-12.53 to 45.40|-4.31 / 106.67||
|ALLOTB/base/tag_adjust|11|6|48|-14.914|0.7500|0.7344|-34.37 to 75.75|||
|ALLOTB/base/tag_trim|11|6|48|21.163|0.9375|0.5312|-9.77 to 46.15|-3.06 / 95.22||
|ALLOTB/base/dual|11|6|48|25.762|0.9375|0.4219|-12.69 to 45.89|-4.77 / 107.79||
|ALLOTB/base/dual_adjust|11|6|48|-7.962|0.8438|0.8750|-29.87 to 78.12|||
|ALLOTB/base/dual_trim|11|6|48|21.519|0.9375|0.5156|-9.85 to 46.84|-3.66 / 96.27||
|ALLOTB/base/range|11|6|48|30.019|0.9688|0.3906|-17.43 to 52.59|-3.42 / 106.99||
|ALLOTB/base/range_adjust|11|6|48|42.043|0.7812|0.8750|-51.79 to 70.96|||
|ALLOTB/base/range_trim|11|6|48|27.652|0.9531|0.5625|-15.18 to 55.78|-2.86 / 98.69||
|ALLOTB/base/separate1|9|5|23|45.350|0.8828|0.2266|-27.85 to 54.06|-0.60 / 133.37|47.83, 0.1500|
|ALLOTB/base/separate2|9|5|23|25.142|0.9258|0.4609|-14.21 to 54.06|-8.43 / 101.42|26.15, 0.3083|
|ALLOTB/base/noHAW|5|4|5|24.883|0.9062|0.2500|-9.28 to 44.48|10.92 / 119.64||
|ALLOTB/base/noJAM|10|5|47|-12.525|0.5938|0.5156|-28.52 to -10.86|44.47 / 13.13||
|ALLOTB/M/range|12|7|49|-10.019|0.5391|0.6328|-29.26 to 30.02|48.31 / -0.66||
|ALLOTB/A/range|12|7|49|15.798|0.9688|0.8359|-23.50 to 31.18|7.14 / 65.25||
|ALLOTB/MA/range|13|8|50|-11.918|0.5195|0.5547|-29.17 to 15.80|47.14 / -11.11||
|ALLOTB/MA/range_adjust|13|8|50|-105.639|0.1914|0.1836|-154.39 to -33.99|||
|ALLOTB/MA/range_trim|13|8|50|-9.505|0.5820|0.5781|-31.63 to 23.09|41.39 / -1.90||
|ALLOTB/MA/separate1|10|6|24|-11.574|0.6094|0.7461|-34.22 to 52.18|41.79 / -4.97|-10.82, 0.6111|
|ALLOTB/MA/separate2|10|6|24|-9.419|0.5430|0.6660|-28.25 to 29.84|43.68 / -2.36|-8.86, 0.7361|
|ALLOTB/MA/separate3|10|6|24|-11.345|0.6953|0.7539|-31.91 to 42.78|33.24 / -12.59|-10.44, 0.7583|
|ALLOTB/MA/noHAW|7|6|7|-12.878|0.5391|0.5547|-28.90 to 15.80|53.86 / -9.09||
|ALLOTB/MA/noJAM|12|7|49|-29.165|0.0195|0.0195|-34.23 to -23.50|60.73 / -81.82||
