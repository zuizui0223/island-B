# B v224 — opportunity-filtered visitation and shared partner conservation

Article B research branch. A/v09 and main unchanged. Integrates v222 owner data and
interprets (does not silently merge) the separate v223 public GIFT bird–insect
checkpoint: contrasting 250/500 m elevation-band-width indices are exploratory,
not pollen flight distances. v223 size/foraging and selfing predictions were not
established; no new causal claim based on them.

## Data expansion
Actions 53251462992 queried 30 regional geographic boxes × two explicit visitation
or pollination relations: all 60 responses returned: 14,616 rows including 60
empty placeholder rows, 14,556 nonempty. Strict polygon containment, exact native
binomials and named visitor guilds: 1,223 distinct matched triples on 44 islands,
140 novel exact links. Ledger 10,893 → 11,033; plant×island portfolios 2,194 →
2,236; islands 99 → 101; same 36 region-origin strata. Dated congener incidences
546 → 553; same-species cross-island incidences 293 → 306. Fixed age-compatible
exclusive sisters still have direct profiles on both tips for only 3/171, and >=2
visitors per tip for one. GloBI records may have generalized study coordinates;
source-local sensitivity retains v216 study IDs. Distinct links are not abundance
or proven pollen delivery, and unobserved partners are not absences.

## Exact opportunity null
Both focal plants must have directly observed visitors. Among other genera on
each island (>=8 named visitors, >=5 plant species, >=3 genera, >=10 links),
random independently chosen distinct visitor sets have the observed degrees
fixed. If a guild has K visitors out of N and focal degree d, its count is
Hypergeom(N,K,d); expected Hellinger squared is 1 minus the dot product of
expected sqrt(count/d) vectors. Expected Sørensen identity dissimilarity uses
the expected shared visitor count exactly. A second independent non-focal
sampling expectation weights visitors by the number of recorded other plant
species, 256 draws per side, deterministic seed. Raw excess = observed minus
expected. BM and fixed OU10 age-transformed indices use log1p of age-normalized
observed distance and of expected raw distance (not expectation of the
log-transformed random distance), and their difference. These are pair
contrasts, not estimated macroevolutionary rates. Geography, pool richness,
age, degree, effort imbalance, origin and between-island pool gap are adjusted
where supported; weighted genus×island pair, archipelago and genus clustered.

## Results
All origins, both plants >=2 visitors, same exact null-eligible species pairs:
within 137 rows, 77 genus×island units, 26 islands, 16 archipelagos. Equal
archipelago mean observed Hellinger squared .204 vs null .316, excess -.112
[archipelago 95% interval -.170,-.053], weighted null excess -.091
[-.153,-.028]. 15/16 archipelagos negative. Identity excess -.218
[-.298,-.138]. Between 155 rows, 74 units on 28 islands, 9 archipelagos:
observed .389 vs .469, excess -.079 [-.260,.102], identity excess -.081
[-.161,-.002]. Not equivalent to a direct within-vs-between causal contrast.
Geological consensus oceanic (manual + GIFT, e.g. New Caledonia excluded):
within 29 rows, 12 islands, 7 archipelagos, excess -.133 [-.270,.005],
all seven negative; between 78 rows, 14 islands, four archipelagos, -.205
[-.497,.086], all four negative. Insufficient for full oceanic regressions.
All-origin within full model FD coefficient +.263 [.061,.465] for observed
guild difference, +.524 [.433,.615] for expected guild difference, -.071
[-.260,.118] for observed-minus-expected difference; weighted excess -.053
[-.261,.156]. The magnitudes of standardized observed and expected slopes are
not directly subtractable. No positive residual FD effect. Both geography
and lineage constraints remain possible. Strict sampled endemic status
is not actual speciation rate; guild/niche and diversification effects
may not be mechanistically coupled.

Same-study sensitivity (v216 source IDs): 70 study×species-pair rows, 20
studies, 11 islands, 8 archipelagos. Observed .147 vs exact opportunity
null .214, excess -.067 [-.116,-.018], 8/8 negative. Holding observed shared
visitor identities, both degrees and pool guild counts fixed with 1,024 random
joint partitions gives null .176; residual -.029 [-.078,.020]. Thus actual
sharing explains part of functional similarity; additional functional sorting
is not clearly supported. Oceanic source-local sample 5 rows only. Same-species
control within the same genus and island pair exploratory; see summaries.

## Measured bee movement
Kendall et al., DOI 10.1002/ecy.3809, Figshare article 18857654 version 8,
public acquisition 53252013061 succeeded after metadata field correction in
failed run 53251933441. Original 425 measurements; 120 positive female
realised maximum observations after exact binomial gate, 47 bee taxa;
publication-balanced log-distance medians. 20 bee taxa matched to observed
visitor keys (1,109 plant-visitor links, 738 plant×island profiles, 55 islands).
165 congener pairs have at least one measured partner on both sides; 64 are
geological-consensus oceanic. At least two matched per side: 51 total.
With >=50% of recorded bee taxa covered and >=5 independent pool taxa per
island, only one archipelago remains, no interpretable global model.
Published movement measurements are not local pollen flow or gene flow.
Separate prior measured ITD data: 2,182 matched links; 191 congener rows with
eligible ITD null; no sufficient oceanic measured-size full model.

## Reproduction
Owner model224.py reads exact prior B source ledger and dated phylogeny, joins
public acquisition artifact and stores owner result. study224.py rechecks
source-local overlap. range224.py uses the original Figshare workbook only,
no predicted ranges. package224.py emits anonymous cross-products and
archipelago-level summary moments, verify224.py replays coefficients, clustered
intervals, and descriptive means/intervals. GitHub Actions run is a numerical
replay, not owner raw-data computation. Full rows remain in private checkpoint.
