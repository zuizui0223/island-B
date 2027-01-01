# v194 — dual roles of biotic opportunity

Nature-oriented B research, separate from A. Fixed v193 owner native roster:
51,881 eligible native angiosperms, 425 islands, 150,531 incidences,
16,581 positive native plant–visitor–island links in 123 islands.
This is an exploratory new fit on existing data, not an independent survey.

## Competing pathways

Mutualist opportunity may support establishment/reproduction/persistence;
functional breadth may separately allow niche differentiation. Biotic release
could also reduce competitive constraints, while losing partners may remove
available interaction niches. Distinguish:

- Global documented potential mean plant-portfolio guild diversity and same-guild
  backup, projected onto native plants, excluding focal genus. Not local supply.
- Observed nonfocal unique visitor guild pairwise FD (1 minus Simpson
  concentration), and observed same-guild backup (proportion of classified
  visitors with at least one additional visitor in the same plant/guild,
  averaged equally across nonfocal genera). Backup is not measured efficacy.
- Observed nonfocal genus-level partner sharing: mean intersection/minimum
  observed genus-specific visitor count minus expectation under independent
  fixed-degree draws from the nonfocal pool. Sharing can represent shared
  supply or competition; it does not measure competition or pollen delivery.
- Measured morphology: mean pairwise squared distance of standardized log
  measurements among bee visitors with complete mass/ITD or length/tongue,
  exact visitor key, no imputation. Existing 429 mass/ITD, 197 length and
  110 tongue records; group-specific coverage and observed identity count.
- Fixed original outcomes: genus-island endemic/native counts, realized
  climatic midpoint disparity, floral color/form/symmetry, sampled splitting
  density and BM/fixed OU time-scaled scores. All outcomes within a panel use
  identical species. Genus fixed effects, equal island weight, geography
  (area, outer and nearest-island separation, relief, fragmentation,
  climate heterogeneity, latitude), observed coverage and effort.
  Report 95% block and genus clustered intervals; exploratory unadjusted
  multiple comparisons. Moderate/strict supports overlap, not independent
  replications. Same-species geographic reference follows v193.

## Results

**Observed pool breadth, climate versus endemic accumulation:** strict
24 islands, 859 genus-island rows, 5,187 matched species-island incidences,
415 endemic incidences, 15 blocks. Joint pool FD + observed backup full
standardized slopes: endemic -0.184 [-0.339,-0.030], climate +0.303
[0.090,0.516], paired difference -0.487 [-0.758,-0.217] (block).
Reduced model difference -0.276 [-0.452,-0.101]; moderate 39 islands,
1091 rows difference -0.506 [-0.609,-0.404], reduced -0.355
[-0.456,-0.254]. All four paired contrasts retain the sign by genus
clustering. Backup also has a negative endemic-minus-climate contrast in
three of these four models, but not strict reduced.

**Potential vs observed scope on exactly the same rows and controls:**
strict climate panel jointly includes both projected portfolio descriptors
and both actual descriptors. For endemic-minus-climate, pooled FD -0.984,
projected portfolio FD +0.718, observed backup -1.191, projected backup
+2.721. Large conditional coefficients and smaller/uncertain local
contrasts under moderate full model warn against interpreting effect sizes
as causal. Moderate reduced same-row joint model: observed pool FD
endemic -0.086, climate +0.253, difference -0.339 [-0.432,-0.246];
projected backup endemic +0.209, climate -0.249, difference +0.458
[0.190,0.727]. The two scopes differ biologically and in ascertainment;
this is not a reversal for the identical measured variable. See bridge
contrast ledger. Projected potential cannot verify successful establishment.

**Shared visitors and floral differentiation:** after joint FD, backup and
geographic/effort adjustment, sharing excess relates negatively to
flower-color disparity on strict 23 islands (401 groups, 44 endemic
incidences): -0.452 [-0.539,-0.364]; moderate 32 islands (477 groups,
44 endemic incidences) -0.297 [-0.432,-0.163]. Both also have negative
genus-cluster intervals. The count-minus-floral contrast is positive in
both full models. Sharing may reflect floral conservatism or common
partners; no direction of cause or competitive release proven.

**Actual geographic visitor contrast:** >=3 observations: 56 exact
island-pair/genus units, 21 island pairs, 41 genera, 9 blocks. Joint
FD, backup, sharing, partner turnover and observation/geographic
distance: FD slope +0.096 [0.031,0.162] and sharing -0.096
[-0.175,-0.016] for congener-minus-conspecific Hellinger excess.
At >=2 visitors 73 units, positive FD +0.079 [-0.002,0.160]; sharing
-0.045 [-0.132,0.043]. Full additional geographic covariates with >=3
insufficient. These are broad congeners, not allopatric endemic
sister species. The v193 strict endemic sample remains insufficient.

**Time-scaled rate conversion not confirmed:** strict dated joint
703 groups / 24 islands; moderate 877 / 38. Pool FD x sampled splitting
density in BM/OU is not positive or stable. No evidence for faster
in-situ speciation due to simple interactions. BM and fixed OU are
descriptive time-scaled realized-climate scores. Morphology matched
support on moderate dated panel is 7 islands for mass/ITD >=30%
coverage, no units for joint length/tongue; insufficient.
Assurance and fragmentation interactions are exploratory, scale/model
dependent. Extensive nulls and insufficient fits retained.

## New independent acquisition

Separate GitHub Actions job fetches literature-identified public archives:
Brée et al. 2026 (10.5281/zenodo.15680633), Roeble et al. 2024
(10.5281/zenodo.11119678 and PMC11343744 supplements), 1,622-species
primary bee morphology compilation (10.5281/zenodo.10139286), and
Safeguard European bee/hoverfly/butterfly traits (10.5281/zenodo.8300431).
Checksums, original tables, and workbook inventory precede exact
taxon/source/unit reconciliation. No new source data are represented
as already integrated in the above results.

## Verification

Owner-side dual.py and bridge.py build restricted joins; no raw private
biological or taxon-level records are committed. All attempted model
summaries are preserved in compact output. Independent public replay
checks all pair fits, joint/sharing/conditional macro families and
potential/direct fits (43 of 91 fitted macro models), and both-threshold
joint bridge models (16 of 64 fitted bridge models), their clustered
intervals and exact contrasts. Full owner-private replay moments retained.
GitHub Actions is aggregate replay + independent public acquisition, not
rerun of restricted original joins.
