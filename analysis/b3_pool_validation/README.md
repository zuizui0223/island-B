# B3 | Out-of-block prediction after expanding the native pool

Exploratory reanalysis, 20 December 2026. The tested outcome is which group has greater mean phylogenetic path length to the unrecorded mainland neighbours, among islands where both groups fill the same gap. Dates and previously seen outcomes preclude prospective validation.

## Evidence and selection

Freeze v20–23 islands, matched cells, distances and rare profiles. Remove every observed matched filler from all predictor pools across both trees, including synonyms where unambiguously linked to WCVP. Remove all documented donor species using the full donor checklists. Native records come from the original ledger plus direct island checklist matches. Tag uses island native assignments and range permits regional WCVP matches for recorded island species. The 13-island extension includes the provisional Ambon and Mindanao pairs. Their naturalization uncertainties remain unresolved. Comparison across islands uses the same matching algorithm. Trait records and flora completeness vary by region.

- [Imada 2012, TR60](https://hbs.bishopmuseum.org/publications/pdf/tr60.pdf). Extract unambiguous end and ind rows with island codes from pdftotext -layout. Only name lines with readable status and island columns enter. This conservative parser misses wrapped names. [Co's Digital Flora](https://philippineplants.org/Families/Asteraceae.html) contributes species explicitly native with Mindanao in their distribution.
- [Natural History Museum plant traits](https://github.com/NaturalHistoryMuseum/plant-traits/blob/main/output/raw/ocr-traits/combined.csv), CC BY. Nonduplicated species and unambiguous states only. Combining these data with the multistate ledger gave no net increase in matched candidates over the multistate ledger with the same checklists.
- Single accepts single states. Ledger admits multiple direct states if every Cartesian combination differs from the same rare target by exactly one axis. External fills missing fields from the museum. Review adds targeted botanical descriptions. This is a sensitivity analysis involving a small, nonrandom set of taxa. The genus option adds low-confidence frozen consensus and is separate.
- [Cyrtandra dentata](https://naturalhistory2.si.edu/botany/hawaiianflora/speciesdescr.cfm?genus=Cyrtandra&species=dentata) cylindrical tube. [Canavalia hawaiiensis](https://naturalhistory2.si.edu/botany/hawaiianflora/speciesdescr.cfm?genus=Canavalia&species=hawaiiensis) keel and wings, retain competing colour codes. [Emilia](https://www.jcu.edu.au/discover-nature-at-jcu/plants/nq-weeds-by-scientific-name2/emilia-sonchifolia), [Heritiera](https://www.nparks.gov.sg/florafaunaweb/flora/2/9/2952) and [Dracontomelon](https://www.nparks.gov.sg/florafaunaweb/flora/3/2/3287) retain ledger colours alongside reviewed floral colours. [Brasenia](https://weedid.missouri.edu/weedinfo.cfm?weed_id=42) has an interpretive open-radial classification. NoBrasenia omits that assignment.
- Gaps uses all rare deficits for each island. Target uses just the rare targets underlying the matched contrast. Review raises target coverage from 1 to 9 of 13 islands, with 8 already reached by admitting multistate records with checklist augmentation. Excluding the Brasenia assignment leaves 8. The NHM data alone cannot be credited with this change. Rooted PD uses expected added branch length under uniform congeneric placements when needed. Mapped uses the mapped part only. S uses log2(1 + count).

## Validation

Train equal-block-weighted linear regression of introduced-minus-native distance on PD. Predict introduced if positive. Baseline predicts the training mean. Block withholds each geographic block. Purge also drops entire training islands sharing a matched filler or mainland comparator with the test block. Three_plain and three withhold Jamaica, Ambon and Mindanao together without and with taxon purging. Only two training blocks remain for three. Constant predictors or fewer than two training blocks trigger the training mean, counted in fallback. Predictor pools can share background taxa. Predictions are conditional on previously defined test targets. No island label was newly collected as a blind test.

In the screened tag panel, review PD with purging predicts all 11 islands as introduced (9 correct, balanced accuracy 0.5). In the extended panel using all gaps it identifies 3 of 4 native-leading islands but misses 3 or 4 of 9 introduced-leading ones. Overall accuracy 9/13 and 8/13 versus 9/13 for always introduced. Balanced accuracy 0.708 and 0.653. Magnitude RMSE increases relative to the training mean. Exact-target PD scores 6/13 on both trees. Out-of-sample direction is not reliably transferable. The three-island purged prediction gap is 22.52 or 7.33 against 209.49 observed. Results are exploratory without multiple-test correction.

## Replay

Use the private v23 parent layout and v22/flora_private.csv, and place this folder at v24. Supply tr60.pdf (convert to h.txt), ast.html and combined.csv from the links above. SHA256 in that order:

- 8545e0771b6def326980409bc88d407e09cc517f2c6d311601be3f0960c138ee
- 2ef29c1e739ae77d999bb0e4c7f1c44ea6f87444a4b999f02766538c6a9881ed
- 7548836b788ad5c9a3a6eaf382c05646ac2b0be73d889092228a3fba9dea5e0b

Run traits.py, cross.py, expand.py and validate.py in order from the parent using Python 3.12, pandas and NumPy. GitHub Actions scores held-out confusion counts and weighted sums of squared errors via check.py. Per-island records remain private. BA is mean recall across the two outcomes. Accuracy counts islands equally and RMSE gives each block equal total weight.
