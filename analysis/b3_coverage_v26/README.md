# B3 v26 | Matching floral coverage within each island

## Finding

In the 11-island panel, the direction of the distance contrast was predicted correctly on 7.85 islands on average after thinning. Always predicting introduced gives 9. Neither native win was recovered on ALLMB. In the provisional 13-island panel, raw accuracy was 11/13 and the mean after thinning was 8.88/13. The mean balanced accuracy was 0.436 and 0.572 respectively. ALLOTB gave 0.430 and 0.571. Only the two provisional contrasts add native wins outside Hawaii. This is retrospective cross-validation on previously analysed islands.

## Origin and traits

Keep the [v25](../b3_relative_pools/) outcome and broad tropical exclusions fixed. Compare earlier origin evidence (prior) to tag with additional island records, noGRIIS omitting the Jamaican supplement and range borrowing WCVP regional status for recorded taxa. MA includes provisional Mindanao and Ambon. Their uncertain outcome labels remain unresolved. Do not use regional occurrence as island-level proof. Conflicting statuses are excluded.

Additional files in sources.sha256:

- [Imada et al. 2025, Bishop Museum TR75](https://www.plantsofhawaii.org/), [workbook](https://editedimages.s3.us-east-1.amazonaws.com/Imadaetal.2025Hawaiianvascularplants.xlsx) as h.xlsx. Use Checklist long and island codes, end/ind and nat only. Omit questionable, extinct and extirpated rows from the additions. Positive additions do not remove legacy records absent in this edition.
- [Co's Digital Flora of the Philippines](https://philippineplants.org/), six Families/{family}.html pages named in the manifest. Require Mindanao in the distribution and native or naturalized annotation. This is partial family coverage.
- [Donaldson et al. 2026, GRIIS Jamaica v1.3](https://cloud.gbif.org/griis/resource?r=griis-jamaica) as jamaica.zip. Use present introduced accepted plant species. Presence does not by itself establish naturalization, hence noGRIIS.
- Use the v24 trait ledger, NHM and reviewed descriptions, plus v25 GloNAF. Rebuild trait cache over the expanded list and map unambiguous WCVP species synonyms. Require all available complete alias profiles to agree on eligibility for the same rare profile. Ledger uses direct species evidence only.

Denominator per origin is WCVP-resolved species in families represented in the direct or reviewed floral database after excluding conflicts, local mainland donors and all recorded v19 tropical fillers on either tree. Count one accepted species per island. The numerator for coverage requires colour, form and symmetry. The candidate count S further requires exactly one mismatch to a rare profile with missing and no shared mainland neighbours. Target restricts to the matched profiles. These are documented pools. Missingness may be nonrandom within each origin.

## Validation and scoring

For each island, draw without replacement from each known pool at the lower coverage rate. Stochastically round sample sizes for equality in expectation. Use hypergeometric draws for S (10,000 iterations, seed 20261220). Independent draws within islands model a thinning experiment. They do not add independent biological replicates. Relative S is (I − N)/(I + N), set to zero when both vanish. Expected uses the ratio of expected counts. Raw uses full counts. Size uses total eligible flora before trait screening.

Refit the v25 block-weighted linear model for introduced minus native distance in each fold and draw. Positive values predict introduced. Purge removes held-out spatial blocks and any training island sharing a filler or missing comparator. Arch also holds Hawaii together. Strict removes shared candidate species, so only a subset is testable. Three jointly holds Jamaica, Mindanao and Ambon. Constant predictors use the training mean. Ensemble classifies the mean predicted distance. Percentiles and fraction beating always-I describe thinning variability only. No inferential p-values are computed.

The basic median coverage is 27.1% introduced and 2.9% native. For MA, direct-only traits yielded 10.18/13 after matching but restricting reviewed traits to observed targets gave 7.80/13. The prediction is sensitive to trait ascertainment. Under strict exclusion only 3 basic islands (all introduced wins) and 4 expanded islands were testable.

## Reproduction

In the private v25 parent environment place this folder at v26 and supply the files above. Run new.py, traits.py, cross.py, count.py and test.py in that order from the parent with Python, NumPy, pandas and openpyxl. The first step reads legacy caches. counts.csv contains denominators, known counts and S. audit.csv counts additions before and after exclusions. islands.csv records per-island diagnostics. GitHub Actions runs python3 check.py on aggregate.json, verifying score histograms and recomputing summary statistics. Island records and raw inputs stay off GitHub.
